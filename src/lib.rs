//! Weighted placement on a preorder tree. The worker fills the three input
//! buffers after resize(), before calling place(). Node 0 means unresolved.
use std::cell::RefCell;

#[derive(Default)]
struct Input {
    parents: Vec<u32>,
    sites: Vec<u32>,
    weights: Vec<f64>,
}

thread_local! { static DATA: RefCell<Input> = RefCell::default(); }

#[no_mangle]
pub extern "C" fn resize(n: usize, k: usize) {
    DATA.with_borrow_mut(|d| {
        d.parents.resize(n, 0);
        d.sites.resize(k, 0);
        d.weights.resize(k, 0.);
    })
}

#[no_mangle]
pub extern "C" fn parents() -> *mut u32 {
    DATA.with_borrow_mut(|d| d.parents.as_mut_ptr())
}
#[no_mangle]
pub extern "C" fn sites() -> *mut u32 {
    DATA.with_borrow_mut(|d| d.sites.as_mut_ptr())
}
#[no_mangle]
pub extern "C" fn weights() -> *mut f64 {
    DATA.with_borrow_mut(|d| d.weights.as_mut_ptr())
}

mod consensus;

fn predict(data: &Input) -> (usize, usize) {
    consensus::predict(data, None)
}

#[no_mangle]
pub extern "C" fn place() -> u64 {
    DATA.with_borrow(|d| {
        let (tip, stable) = predict(d);
        (stable as u64) << 32 | tip as u64
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn one_site_tip_and_stable_parent() {
        let data = Input {
            parents: vec![0, 0, 1, 1],
            sites: vec![1, 1, 2, 3],
            weights: vec![4., 4., 4., -4.],
        };
        assert_eq!(predict(&data), (2, 1));
    }

    #[test]
    fn no_direct_support() {
        let data = Input {
            parents: vec![0, 0, 1, 1, 1],
            sites: vec![2],
            weights: vec![-4.],
        };
        assert_eq!(predict(&data), (0, 0));
    }

    #[test]
    fn conflicting_siblings_support_their_parent() {
        let data = Input {
            parents: vec![0, 0, 1, 1],
            sites: vec![1, 1, 2, 3],
            weights: vec![4., 4., 5., 5.],
        };
        assert_eq!(predict(&data), (1, 1));
    }
}
