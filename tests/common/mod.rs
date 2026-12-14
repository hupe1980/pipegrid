use pipegrid::Solution;

/// The net mass flow into every supplied junction, from the result tables.
pub fn imbalances(sol: &Solution) -> (Vec<f64>, f64) {
    let tables = sol.tables();
    let table = |name: &str| tables.iter().find(|t| t.name == name).unwrap();
    let ints = |t: &pipegrid::Table, c: &str| match t.column(c) {
        Some(pipegrid::Values::I64(v)) => v.iter().map(|&x| usize::try_from(x).unwrap()).collect::<Vec<_>>(),
        _ => panic!("{c}"),
    };
    let nums = |t: &pipegrid::Table, c: &str| match t.column(c) {
        Some(pipegrid::Values::F64(v)) => v.clone(),
        _ => panic!("{c}"),
    };
    let mut net = vec![0.0; table("junctions").rows()];
    let mut largest = 0.0_f64;
    for (name, from, to) in [
        ("pipes", "from", "to"),
        ("valves", "from", "to"),
        ("pumps", "from", "to"),
        ("plants", "inlet", "outlet"),
        ("consumers", "inlet", "outlet"),
    ] {
        let t = table(name);
        for ((a, b), q) in ints(t, from).into_iter().zip(ints(t, to)).zip(nums(t, "mdot_kg_per_s")) {
            if q.is_finite() {
                net[a] -= q;
                net[b] += q;
                largest = largest.max(q.abs());
            }
        }
    }
    for (name, sign) in [("feeds", 1.0), ("sources", 1.0), ("sinks", -1.0)] {
        let t = table(name);
        for (j, q) in ints(t, "junction").into_iter().zip(nums(t, "mdot_kg_per_s")) {
            if q.is_finite() {
                net[j] += sign * q;
            }
        }
    }
    (net, largest)
}
