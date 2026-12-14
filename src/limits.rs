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
    /// The largest number of scenarios of a batch (default 1 million).
    pub scenarios: u64,
}

impl Default for Limits {
    fn default() -> Limits {
        Limits { bytes: 256 * 1024 * 1024, elements: 10_000_000, scenarios: 1_000_000 }
    }
}

impl Limits {
    pub(crate) fn check_bytes(&self, len: usize) -> Result<(), Error> {
        let actual = len as u64;
        if actual > self.bytes {
            return Err(Error::Limit { what: "bytes", limit: self.bytes, actual });
        }
        Ok(())
    }

    pub(crate) fn check_elements(&self, count: usize) -> Result<(), Error> {
        let actual = count as u64;
        if actual > self.elements {
            return Err(Error::Limit { what: "elements", limit: self.elements, actual });
        }
        Ok(())
    }

    /// Check a scenario count before allocating or packing profile values.
    ///
    /// # Errors
    /// Returns [`Error::Limit`] when the count exceeds [`Limits::scenarios`].
    pub fn check_scenarios(&self, count: usize) -> Result<(), Error> {
        let actual = count as u64;
        if actual > self.scenarios {
            return Err(Error::Limit { what: "scenarios", limit: self.scenarios, actual });
        }
        Ok(())
    }
}
