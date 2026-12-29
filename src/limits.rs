//! Bounds on untrusted input, checked before parsing (bytes), before building (elements) and
//! before solving a batch (scenarios).

use crate::error::Error;

/// Limits on the size of a network file and of a batch.
///
/// The defaults suit trusted files. Solve time grows with how densely a network is meshed,
/// not only with its size, so a service that solves networks from untrusted users should
/// set much lower limits and bound the time it allows a solve.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// The largest input in bytes (default 256 MiB).
    pub bytes: u64,
    /// The largest number of junctions and elements together (default 10 million).
    pub elements: u64,
    /// The largest number of scenarios of a batch, or of time steps of a water network (default 1 million).
    pub scenarios: u64,
    /// The largest results of a water network's simulation in bytes (default 4 GiB). A batch
    /// has [`Batch::max_output_bytes`](crate::Batch::max_output_bytes).
    pub result_bytes: u64,
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            bytes: 256 * 1024 * 1024,
            elements: 10_000_000,
            scenarios: 1_000_000,
            result_bytes: 4 * 1024 * 1024 * 1024,
        }
    }
}

impl Limits {
    /// An input of `actual` against `limit`, both counted in `what`.
    pub(crate) fn check(what: &'static str, limit: u64, actual: usize) -> Result<(), Error> {
        let actual = actual as u64;
        if actual > limit { Err(Error::Limit { what, limit, actual }) } else { Ok(()) }
    }

    pub(crate) fn check_bytes(&self, len: usize) -> Result<(), Error> {
        Limits::check("bytes", self.bytes, len)
    }

    pub(crate) fn check_elements(&self, count: usize) -> Result<(), Error> {
        Limits::check("elements", self.elements, count)
    }

    /// Check a scenario count before allocating or packing profile values.
    ///
    /// # Errors
    /// Returns [`Error::Limit`] when the count exceeds [`Limits::scenarios`].
    pub fn check_scenarios(&self, count: usize) -> Result<(), Error> {
        Limits::check("scenarios", self.scenarios, count)
    }
}
