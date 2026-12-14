//! Sparse LU: a fixed pattern with a fill-reducing order computed once, refilled values, and
//! solves.
//!
//! Network matrices are structurally symmetric and very sparse. The columns are ordered by
//! approximate minimum degree on the pattern of `A + Aᵀ` (Amestoy, Davis & Duff 1996, SIAM J.
//! Matrix Anal. Appl. 17(4), see [`minimum_degree`]) and factorised by left-looking sparse LU,
//! whose work is proportional to the arithmetic (Gilbert & Peierls 1988, SIAM J. Sci. Stat.
//! Comput. 9(5)). Pivots are chosen by threshold partial pivoting that prefers the diagonal,
//! which keeps the order's low fill (Duff, Erisman & Reid 2017, *Direct Methods for Sparse
//! Matrices*, 2nd ed., §5.2.3 and §7.2), as circuit simulators do (Davis & Palamadai Natarajan
//! 2010, ACM TOMS 37(3), §2).
//!
//! The arithmetic is plain `f64` in a fixed order, without fused multiply-add and without
//! asking the processor what it supports: the same inputs give the same bits on every
//! platform. Every index is built here from a checked pattern.
#![allow(clippy::indexing_slicing)]

/// A diagonal entry is the pivot unless it is this much smaller than the largest candidate.
const PIVOT_THRESHOLD: f64 = 1e-3;

/// No row, no column.
const NONE: u32 = u32::MAX;

/// The linear system could not be factorised: the matrix is singular.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Singular;

/// A square sparsity pattern with its column order, filled with values in entry order.
pub(crate) struct Pattern {
    n: usize,
    /// By columns: the rows of column `c` are `rows[starts[c]..starts[c + 1]]`.
    starts: Vec<u32>,
    rows: Vec<u32>,
    /// Where each entry's value is added.
    slots: Vec<u32>,
    order: Vec<usize>,
}

impl Pattern {
    /// A pattern of `n × n` with the given (row, column) entries; duplicates are summed.
    pub fn new(n: usize, entries: &[(usize, usize)]) -> Result<Pattern, Singular> {
        if n >= NONE as usize || 2 * entries.len() >= NONE as usize {
            return Err(Singular);
        }
        let mut starts = vec![0u32; n + 1];
        for &(r, c) in entries {
            if r >= n || c >= n {
                return Err(Singular);
            }
            starts[c + 1] += 1;
        }
        for c in 0..n {
            starts[c + 1] += starts[c];
        }
        // Entries sorted by column, then duplicates of a row joined at its first slot.
        let mut next = starts.clone();
        let mut sorted = vec![0u32; entries.len()];
        for (k, &(_, c)) in entries.iter().enumerate() {
            sorted[next[c] as usize] = k as u32;
            next[c] += 1;
        }
        let mut rows: Vec<u32> = Vec::with_capacity(entries.len());
        let mut slots = vec![0u32; entries.len()];
        let mut slot_of_row = vec![NONE; n];
        for c in 0..n {
            let (from, to) = (starts[c] as usize, starts[c + 1] as usize);
            let first = rows.len() as u32;
            for &k in &sorted[from..to] {
                let r = entries[k as usize].0;
                if slot_of_row[r] == NONE || slot_of_row[r] < first {
                    slot_of_row[r] = rows.len() as u32;
                    rows.push(r as u32);
                }
                slots[k as usize] = slot_of_row[r];
            }
            starts[c] = first;
        }
        starts[n] = rows.len() as u32;
        Ok(Pattern { n, starts, rows, slots, order: minimum_degree(n, entries) })
    }

    /// The numeric LU of the pattern filled with `values` (one per entry, in entry order).
    pub fn factor(&self, values: &[f64]) -> Result<Factor, Singular> {
        if values.len() != self.slots.len() {
            return Err(Singular);
        }
        let n = self.n;
        let mut a = vec![0.0; self.rows.len()];
        for (&slot, &v) in self.slots.iter().zip(values) {
            a[slot as usize] += v;
        }
        let mut f = Factor {
            n,
            l: Columns::new(n, 2 * a.len()),
            u: Columns::new(n, 2 * a.len()),
            inverse_diagonal: Vec::with_capacity(n),
            row_at: vec![0; n],
            column_at: self.order.iter().map(|&c| c as u32).collect(),
        };
        // The pivot step of each row, once it is one.
        let mut step_of = vec![NONE; n];
        let mut x = vec![0.0; n];
        // Rows marked with the step whose column reaches them.
        let mut mark = vec![NONE; n];
        let mut reach = Reach::default();
        for (k, &column) in self.order.iter().enumerate() {
            let range = self.starts[column] as usize..self.starts[column + 1] as usize;
            reach.run(&self.rows[range.clone()], k as u32, &step_of, &f.l, &mut mark);
            for (&r, &v) in self.rows[range.clone()].iter().zip(&a[range]) {
                x[r as usize] = v;
            }
            // Earlier steps in topological order: their rows hold the entries of U.
            for &r in reach.eliminated.iter().rev() {
                let (r, step) = (r as usize, step_of[r as usize]);
                let v = core::mem::take(&mut x[r]);
                for (i, l) in f.l.column(step as usize) {
                    x[i as usize] -= l * v;
                }
                f.u.push(step, v);
            }
            f.u.close();
            let mut pivot = (NONE, 0.0f64);
            let mut diagonal = None;
            for &r in &reach.open {
                let size = x[r as usize].abs();
                if size.is_nan() {
                    return Err(Singular);
                }
                if size > pivot.1 {
                    pivot = (r, size);
                }
                if r as usize == column {
                    diagonal = Some(size);
                }
            }
            if pivot.0 == NONE || !pivot.1.is_finite() {
                return Err(Singular);
            }
            let row = match diagonal {
                Some(size) if size >= PIVOT_THRESHOLD * pivot.1 => column,
                _ => pivot.0 as usize,
            };
            let inverse = 1.0 / core::mem::take(&mut x[row]);
            if !inverse.is_finite() {
                return Err(Singular);
            }
            step_of[row] = k as u32;
            f.row_at[k] = row as u32;
            f.inverse_diagonal.push(inverse);
            for &r in &reach.open {
                if r as usize != row {
                    f.l.push(r, core::mem::take(&mut x[r as usize]) * inverse);
                }
            }
            f.l.close();
        }
        if !(f.l.value.iter().chain(&f.u.value).all(|v| v.is_finite())) {
            return Err(Singular);
        }
        // The rows of L by pivot step.
        for r in &mut f.l.index {
            *r = step_of[*r as usize];
        }
        Ok(f)
    }
}

/// The rows a column of `A` reaches through the columns of `L` found so far (Gilbert & Peierls
/// 1988, §3).
#[derive(Default)]
struct Reach {
    /// Rows that are pivots, each after the rows it updates (reverse topological order).
    eliminated: Vec<u32>,
    /// Rows still without a pivot.
    open: Vec<u32>,
    /// The path followed: a row and the position of its next neighbour in `L`.
    path: Vec<(u32, u32)>,
}

impl Reach {
    fn run(&mut self, from: &[u32], step: u32, step_of: &[u32], l: &Columns, mark: &mut [u32]) {
        self.eliminated.clear();
        self.open.clear();
        for &start in from {
            let mut visit = Some(start);
            loop {
                if let Some(r) = visit.take() {
                    if mark[r as usize] != step {
                        mark[r as usize] = step;
                        match step_of[r as usize] {
                            NONE => self.open.push(r),
                            s => self.path.push((r, l.starts[s as usize])),
                        }
                    }
                }
                let Some((r, next)) = self.path.last_mut() else { break };
                if *next < l.starts[step_of[*r as usize] as usize + 1] {
                    visit = Some(l.index[*next as usize]);
                    *next += 1;
                } else {
                    self.eliminated.push(*r);
                    self.path.pop();
                }
            }
        }
    }
}

/// Sparse columns, filled one after another.
struct Columns {
    starts: Vec<u32>,
    index: Vec<u32>,
    value: Vec<f64>,
}

impl Columns {
    fn new(n: usize, capacity: usize) -> Columns {
        let mut starts = Vec::with_capacity(n + 1);
        starts.push(0);
        Columns { starts, index: Vec::with_capacity(capacity), value: Vec::with_capacity(capacity) }
    }

    fn push(&mut self, index: u32, value: f64) {
        self.index.push(index);
        self.value.push(value);
    }

    fn close(&mut self) {
        self.starts.push(self.index.len() as u32);
    }

    #[inline]
    fn column(&self, j: usize) -> impl DoubleEndedIterator<Item = (u32, f64)> + '_ {
        let range = self.starts[j] as usize..self.starts[j + 1] as usize;
        self.index[range.clone()].iter().copied().zip(self.value[range].iter().copied())
    }
}

/// A numeric LU factorisation `P·A·Q = L·U`, its indices pivot steps.
pub(crate) struct Factor {
    n: usize,
    /// Below the unit diagonal.
    l: Columns,
    /// Above the diagonal.
    u: Columns,
    inverse_diagonal: Vec<f64>,
    /// The row and the column of `A` at each step.
    row_at: Vec<u32>,
    column_at: Vec<u32>,
}

impl Factor {
    /// Solve in place for one vector of length `n` (another length is left unchanged).
    pub fn solve_vec(&self, x: &mut [f64]) {
        if x.len() != self.n {
            return;
        }
        let mut work: Vec<f64> = self.row_at.iter().map(|&r| x[r as usize]).collect();
        for j in 0..self.n {
            let v = work[j];
            if v != 0.0 {
                for (i, l) in self.l.column(j) {
                    work[i as usize] -= l * v;
                }
            }
        }
        for j in (0..self.n).rev() {
            let v = work[j] * self.inverse_diagonal[j];
            work[j] = v;
            if v != 0.0 {
                for (i, u) in self.u.column(j) {
                    work[i as usize] -= u * v;
                }
            }
        }
        for (&c, &v) in self.column_at.iter().zip(&work) {
            x[c as usize] = v;
        }
    }
}

/// Variables by degree: doubly linked lists, the last one put in first.
struct Buckets {
    first: Vec<u32>,
    next: Vec<u32>,
    previous: Vec<u32>,
    degree: Vec<u32>,
    /// No list below is filled.
    lowest: usize,
}

impl Buckets {
    fn put(&mut self, i: u32, degree: u32) {
        let (d, k) = (degree as usize, i as usize);
        let old = core::mem::replace(&mut self.first[d], i);
        (self.next[k], self.previous[k], self.degree[k]) = (old, NONE, degree);
        if old != NONE {
            self.previous[old as usize] = i;
        }
        self.lowest = self.lowest.min(d);
    }

    fn remove(&mut self, i: u32) {
        let (next, previous) = (self.next[i as usize], self.previous[i as usize]);
        match previous {
            NONE => self.first[self.degree[i as usize] as usize] = next,
            p => self.next[p as usize] = next,
        }
        if next != NONE {
            self.previous[next as usize] = previous;
        }
    }

    /// Takes a variable of the lowest degree.
    fn take(&mut self) -> Option<u32> {
        while *self.first.get(self.lowest)? == NONE {
            self.lowest += 1;
        }
        let i = self.first[self.lowest];
        self.remove(i);
        Some(i)
    }
}

/// The neighbours of every variable, duplicates and the diagonal left out: those of `i` are
/// `list[starts[i]..][..length[i]]`.
fn neighbours(n: usize, entries: &[(usize, usize)]) -> (Vec<usize>, Vec<u32>, Vec<u32>) {
    let mut starts = vec![0usize; n + 1];
    for &(r, c) in entries.iter().filter(|(r, c)| r != c) {
        starts[r + 1] += 1;
        starts[c + 1] += 1;
    }
    for i in 0..n {
        starts[i + 1] += starts[i];
    }
    let mut list = vec![0u32; starts[n]];
    let mut length = vec![0u32; n];
    for &(r, c) in entries.iter().filter(|(r, c)| r != c) {
        for (a, b) in [(r, c), (c, r)] {
            list[starts[a] + length[a] as usize] = b as u32;
            length[a] += 1;
        }
    }
    let mut seen = vec![NONE; n];
    for i in 0..n {
        let mut kept = 0;
        for k in starts[i]..starts[i] + length[i] as usize {
            let j = list[k];
            if seen[j as usize] != i as u32 {
                seen[j as usize] = i as u32;
                list[starts[i] + kept] = j;
                kept += 1;
            }
        }
        length[i] = kept as u32;
    }
    (starts, list, length)
}

/// Moves variable `i` and those merged into it to `order`.
fn eliminate(i: usize, order: &mut Vec<usize>, merged: &mut [Vec<u32>]) {
    let mut next = order.len();
    order.push(i);
    while let Some(&i) = order.get(next) {
        order.extend(core::mem::take(&mut merged[i]).into_iter().map(|j| j as usize));
        next += 1;
    }
}

/// A fill-reducing elimination order of the pattern of `A + Aᵀ` by approximate minimum degree
/// on the quotient graph (Amestoy, Davis & Duff 1996, SIAM J. Matrix Anal. Appl. 17(4)): an
/// eliminated variable becomes an element that stands for the clique of its neighbours; elements
/// next to a new one are absorbed (§2), degrees are bounded from above by the sizes of the
/// elements outside the new one (§4), and variables with the same neighbours are eliminated
/// together (§3).
fn minimum_degree(n: usize, entries: &[(usize, usize)]) -> Vec<usize> {
    let (starts, mut list, mut length) = neighbours(n, entries);
    // The elements next to a variable; the variables of an element.
    let mut elements: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); n];
    // How many columns a variable stands for (0: eliminated or merged), and which others.
    let mut weight = vec![1u32; n];
    let mut merged: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut queue = Buckets {
        first: vec![NONE; n],
        next: vec![NONE; n],
        previous: vec![NONE; n],
        degree: vec![0; n],
        lowest: 0,
    };
    for i in (0..n).rev() {
        queue.put(i as u32, length[i]);
    }
    let mut mark = vec![NONE; n];
    // Per element: the pivot that measured it last, and its weight outside that pivot's element.
    let mut outside = vec![(NONE, 0u32); n];
    let mut keys: Vec<(u64, u32)> = Vec::new();
    let mut stamps = vec![0u64; n];
    let mut stamp = 0;
    let mut order = Vec::with_capacity(n);
    while let Some(p) = queue.take() {
        let pivot = p as usize;
        // The new element: the neighbours of the pivot and of the elements it absorbs.
        mark[pivot] = p;
        let mut element = Vec::new();
        let mut total = 0;
        let mut add = |from: &[u32], element: &mut Vec<u32>| {
            for &i in from {
                if weight[i as usize] > 0 && mark[i as usize] != p {
                    mark[i as usize] = p;
                    total += weight[i as usize];
                    element.push(i);
                }
            }
        };
        add(&list[starts[pivot]..][..length[pivot] as usize], &mut element);
        for e in core::mem::take(&mut elements[pivot]) {
            add(&core::mem::take(&mut members[e as usize]), &mut element);
        }
        eliminate(pivot, &mut order, &mut merged);
        weight[pivot] = 0;
        // The weight of each neighbouring element outside the new one; an absorbed one is empty.
        for &i in &element {
            for &e in &elements[i as usize] {
                let e = e as usize;
                if outside[e].0 != p {
                    outside[e] = (p, members[e].iter().map(|&j| weight[j as usize]).sum());
                }
                outside[e].1 = outside[e].1.saturating_sub(weight[i as usize]);
            }
        }
        keys.clear();
        for &v in &element {
            let i = v as usize;
            queue.remove(v);
            // The new element stands for the edges between its variables; an element with
            // nothing outside it is part of it.
            let own = &mut list[starts[i]..][..length[i] as usize];
            let (mut kept, mut beyond, mut hash) = (0, 0, 0u64);
            for k in 0..own.len() {
                let j = own[k];
                if weight[j as usize] > 0 && mark[j as usize] != p {
                    own[kept] = j;
                    kept += 1;
                    beyond += weight[j as usize];
                    hash = hash.wrapping_add(u64::from(j) + 1);
                }
            }
            length[i] = kept as u32;
            elements[i].retain(|&e| {
                let size = outside[e as usize].1;
                beyond += size;
                hash = hash.wrapping_add(if size > 0 { u64::from(e) + 1 } else { 0 });
                size > 0
            });
            if beyond == 0 {
                // Nothing but the new element: eliminating it now adds no fill.
                eliminate(i, &mut order, &mut merged);
                total -= weight[i];
                weight[i] = 0;
                continue;
            }
            queue.degree[i] = queue.degree[i].min(beyond);
            elements[i].push(p);
            keys.push((hash, v));
        }
        // Variables with the same neighbours become one.
        keys.sort_unstable();
        for a in 0..keys.len() {
            let (hash, i) = (keys[a].0, keys[a].1 as usize);
            if weight[i] == 0 {
                continue;
            }
            let mut compared = false;
            for &(_, j) in keys[a + 1..].iter().take_while(|(other, _)| *other == hash) {
                let j = j as usize;
                if weight[j] == 0 || length[j] != length[i] || elements[j].len() != elements[i].len() {
                    continue;
                }
                if !compared {
                    compared = true;
                    stamp += 1;
                    for &x in list[starts[i]..][..length[i] as usize].iter().chain(&elements[i]) {
                        stamps[x as usize] = stamp;
                    }
                }
                let same = |x: &u32| stamps[*x as usize] == stamp;
                if list[starts[j]..][..length[j] as usize].iter().chain(&elements[j]).all(same) {
                    weight[i] += weight[j];
                    weight[j] = 0;
                    merged[i].push(j as u32);
                    elements[j] = Vec::new();
                }
            }
        }
        element.retain(|&i| weight[i as usize] > 0);
        let left = (n - order.len()) as u32;
        for &i in &element {
            let k = i as usize;
            let within = total - weight[k];
            queue.put(i, (queue.degree[k] + within).min(left - weight[k]));
        }
        members[pivot] = element;
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A small deterministic generator (`SplitMix64`; Steele, Lea & Flood 2014, OOPSLA).
    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let z = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }

        fn number(&mut self) -> f64 {
            self.below(2001) as f64 / 1000.0 - 1.0
        }
    }

    #[test]
    fn pivots_on_a_zero_diagonal_and_refuses_a_singular_matrix() {
        // [[0, 1], [1, 0]]: needs a row exchange.
        let p = Pattern::new(2, &[(0, 0), (0, 1), (1, 0), (1, 1)]).unwrap();
        let f = p.factor(&[0.0, 1.0, 1.0, 0.0]).unwrap();
        let mut x = [2.0, 3.0];
        f.solve_vec(&mut x);
        assert_eq!(x, [3.0, 2.0]);
        assert!(p.factor(&[1.0, 1.0, 1.0, 1.0]).is_err());
    }

    /// Random matrices, from nearly empty to dense, without a symmetric structure, with
    /// duplicates and zeros on the diagonal: the residual is at rounding level.
    #[test]
    fn solves_random_systems() {
        let mut rng = Rng(7);
        for trial in 0..400 {
            let n = 1 + rng.below(60);
            let mut entries: Vec<(usize, usize)> = (0..n).map(|i| (i, (i + trial) % n)).collect();
            let mut values: Vec<f64> = (0..n).map(|_| 1.0 + rng.number().abs()).collect();
            for _ in 0..rng.below(1 + n * (1 + trial % 12)) {
                entries.push((rng.below(n), rng.below(n)));
                values.push(rng.number());
            }
            let pattern = Pattern::new(n, &entries).unwrap();
            let mut order = pattern.order.clone();
            order.sort_unstable();
            assert!(order.into_iter().eq(0..n), "a permutation");
            let factor = pattern.factor(&values).unwrap();
            let b: Vec<f64> = (0..n).map(|_| rng.number()).collect();
            let mut x = b.clone();
            factor.solve_vec(&mut x);
            let mut r = b.clone();
            for (&(i, j), v) in entries.iter().zip(&values) {
                r[i] -= v * x[j];
            }
            let size = x.iter().fold(1.0f64, |a, x| a.max(x.abs()));
            assert!(r.iter().all(|r| r.abs() < 1e-9 * size), "n {n}, trial {trial}");
        }
    }

    /// Random patterns with NaN, infinite and zero values never panic: a solution or `Singular`.
    #[test]
    fn wild_values_end_in_a_solution_or_singular() {
        let mut rng = Rng(11);
        let wild = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, 1e308, -1e-308, 1.0];
        for _ in 0..300 {
            let n = 1 + rng.below(20);
            let entries: Vec<(usize, usize)> =
                (0..rng.below(4 * n)).map(|_| (rng.below(n), rng.below(n))).collect();
            let values: Vec<f64> = entries.iter().map(|_| wild[rng.below(wild.len())]).collect();
            if let Ok(f) = Pattern::new(n, &entries).unwrap().factor(&values) {
                let mut x = vec![1.0; n];
                f.solve_vec(&mut x);
            }
        }
    }

    /// A tree is eliminated without fill (Tinney & Walker 1967, Proc. IEEE 55(11)): `L` and `U`
    /// hold one entry per edge each.
    #[test]
    fn a_radial_network_fills_nothing() {
        let mut rng = Rng(3);
        let n = 500;
        let mut entries: Vec<(usize, usize)> = (0..n).map(|i| (i, i)).collect();
        for i in 1..n {
            let parent = rng.below(i);
            entries.extend([(i, parent), (parent, i)]);
        }
        let values: Vec<f64> = entries.iter().map(|(r, c)| if r == c { 50.0 } else { -1.0 }).collect();
        let f = Pattern::new(n, &entries).unwrap().factor(&values).unwrap();
        assert_eq!((f.l.index.len(), f.u.index.len()), (n - 1, n - 1));
    }

    #[test]
    fn refuses_what_is_no_system() {
        let one = |v: f64| Pattern::new(1, &[(0, 0)]).unwrap().factor(&[v]).err();
        assert_eq!(one(2.0), None);
        for v in [0.0, f64::NAN, f64::INFINITY, 1e-320] {
            assert_eq!(one(v), Some(Singular), "{v}");
        }
        assert!(Pattern::new(2, &[(0, 2)]).is_err());
        assert!(Pattern::new(2, &[(0, 0), (1, 1)]).unwrap().factor(&[1.0]).is_err(), "a value is missing");
        assert!(Pattern::new(2, &[(0, 0)]).unwrap().factor(&[1.0]).is_err(), "an empty column");
        let nothing = Pattern::new(0, &[]).unwrap().factor(&[]).unwrap();
        nothing.solve_vec(&mut []);
    }
}
