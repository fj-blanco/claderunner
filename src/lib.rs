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

fn predict(data: &Input) -> (usize, usize) {
    const MAJORITY: f64 = 0.5 + 1e-12;
    let n = data.parents.len();
    let mut end: Vec<_> = (1..=n).collect();
    for i in (1..n).rev() {
        let p = data.parents[i] as usize;
        assert!(p < i);
        end[p] = end[p].max(end[i]);
    }
    let mut local = vec![0.; n];
    let mut best = vec![0.0_f64; n];
    let entries = || {
        data.sites
            .iter()
            .zip(&data.weights)
            .map(|(&i, &x)| (i as usize, x))
    };
    for (i, x) in entries() {
        local[i] += x;
        best[i] = best[i].max(x);
    }
    let mut score = local.clone();
    for i in 1..n {
        score[i] += score[data.parents[i] as usize];
    }
    let max = score.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut prefix = vec![0.; n + 1];
    for i in 0..n {
        prefix[i + 1] = prefix[i] + (score[i] - max).exp();
    }
    let mass = |i: usize| (prefix[end[i]] - prefix[i]) / prefix[n];
    let inside = |a: usize, b: usize| a <= b && b < end[a];
    let mut tip = 0;
    for i in (1..n).rev() {
        let m = mass(i);
        if local[i] <= 1e-10 || m <= MAJORITY {
            continue;
        }
        if tip == 0 {
            tip = i;
        }
        if local[i] - best[i] <= 1e-10 {
            continue;
        }
        // With the fixed site cap a larger majority cannot flip in one deletion.
        if m < 0.9991
            && entries().any(|(j, x)| {
                let both = if inside(i, j) {
                    mass(j)
                } else if inside(j, i) {
                    m
                } else {
                    0.
                };
                let delta = (-x).exp_m1();
                m + delta * both <= MAJORITY * (1. + delta * mass(j))
            })
        {
            continue;
        }
        return (tip, i);
    }
    (tip, 0)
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
