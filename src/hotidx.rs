//! Indexing for the DP hot loops (forward/backward/posterior/relax).
//!
//! The kernels index with bounds that are established once at entry
//! (asserted lengths, `u8` residues into 256-entry tables, sparse columns
//! `< ly` guaranteed by the `MySparseMx` constructors), so by default they
//! skip per-access bounds checks. With the opt-in `validateinput` feature
//! every access is bounds-checked instead (about 3% slower on -align),
//! turning any violated invariant into a clean panic rather than UB.

pub trait HotIdx<T> {
    /// # Safety
    /// `i < self.len()` must hold unless the `validateinput` feature is on.
    unsafe fn hget(&self, i: usize) -> &T;
    /// # Safety
    /// `i < self.len()` must hold unless the `validateinput` feature is on.
    unsafe fn hget_mut(&mut self, i: usize) -> &mut T;
}

impl<T> HotIdx<T> for [T] {
    #[inline(always)]
    unsafe fn hget(&self, i: usize) -> &T {
        #[cfg(feature = "validateinput")]
        {
            &self[i]
        }
        #[cfg(not(feature = "validateinput"))]
        // SAFETY: caller guarantees `i < self.len()`.
        unsafe {
            self.get_unchecked(i)
        }
    }

    #[inline(always)]
    unsafe fn hget_mut(&mut self, i: usize) -> &mut T {
        #[cfg(feature = "validateinput")]
        {
            &mut self[i]
        }
        #[cfg(not(feature = "validateinput"))]
        // SAFETY: caller guarantees `i < self.len()`.
        unsafe {
            self.get_unchecked_mut(i)
        }
    }
}
