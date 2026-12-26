// Placement H. Indices follow preorder. An observed edge represents its
// own endpoint and all downstream stops before the next observed edge.
use super::Input;
const HALF: f64 = 0.5 + 1e-12;
const ZERO: f64 = 1e-10;

// Integral over the unknown fraction traversed on the terminal edge.
// Multiply linear factors in the Bernstein basis. All terms are positive.
fn log_average(xs: &[f64]) -> f64 {
    match xs {
        [] => return 0.,
        [x] => return (0.5 * (1. + x.exp())).ln(),
        _ => {}
    }
    let mut poly = Vec::with_capacity(xs.len() + 1);
    poly.push(1.);
    let mut scale = 0.;
    for &w in xs {
        let n = poly.len();
        let a = (-w.max(0.)).exp();
        let b = w.min(0.).exp();
        poly.push(0.);
        let mut high: f64 = 0.;
        for i in (0..=n).rev() {
            let prev = if i == 0 { 0. } else { poly[i - 1] };
            poly[i] = ((n - i) as f64 * a * poly[i] + i as f64 * b * prev) / n as f64;
            high = high.max(poly[i]);
        }
        for v in &mut poly {
            *v /= high;
        }
        scale += w.max(0.) + high.ln();
    }
    scale + (poly.iter().sum::<f64>() / poly.len() as f64).ln()
}

#[derive(Default, Clone, Copy)]
struct Prior {
    stop: f64,
    beyond: f64,
}

#[derive(Default, Clone, Copy)]
struct Class {
    full: Prior,
    visible: Prior,
}

impl Class {
    fn log_weight(self, xs: &[f64], sum: f64) -> f64 {
        let tip = log_average(xs);
        let peak = tip.max(sum);
        let end = (tip - peak).exp();
        let pass = (sum - peak).exp();
        let log = |p: Prior| (p.stop * end + p.beyond * pass).ln();
        peak + (log(self.full) + log(self.visible)) / 2.
    }
}

struct Change {
    node: usize,
    through: f64,
    uniform: f64,
    pooled: f64,
}

// neutral is used by the direct leave-one-out oracle in the tests.
// A masked site retains its position in the panel but has log odds zero.
pub(super) fn predict(data: &Input, neutral: Option<usize>) -> (usize, usize) {
    let n = data.parents.len();
    let parent = |i: usize| data.parents[i] as usize;
    let mut buckets = vec![Vec::new(); n];
    for (j, (&i, &x)) in data.sites.iter().zip(&data.weights).enumerate() {
        if i != 0 && x != 0. {
            buckets[i as usize].push(if neutral == Some(j) { 0. } else { x });
        }
    }
    let typed = |i: usize| !buckets[i].is_empty();
    let mut end: Vec<_> = (1..=n).collect();
    let mut degree = vec![0usize; n];
    let mut kids = vec![0usize; n];
    for i in (1..n).rev() {
        let p = parent(i);
        assert!(p < i);
        degree[p] += 1;
        if typed(i) || kids[i] > 0 {
            kids[p] += 1;
        }
        end[p] = end[p].max(end[i]);
    }
    let mut classes = vec![Class::default(); n];
    let mut rep = vec![0usize; n];
    let mut local = vec![0.; n];
    let mut path = vec![0.; n];
    let mut live = vec![0];
    for i in 0..n {
        let p = parent(i);
        let unary = i != 0 && !typed(i) && kids[i] == 1;
        let full = if i == 0 { 1. } else { classes[p].full.stop } / (1 + degree[i]) as f64;
        let visible = if i == 0 {
            1.
        } else if typed(i) || kids[i] > 0 {
            classes[p].visible.stop
        } else {
            0.
        } / if unary { 1. } else { (1 + kids[i]) as f64 };
        classes[i].full.stop = full;
        classes[i].visible.stop = visible;
        if i == 0 {
            continue;
        }
        if typed(i) {
            live.push(i);
            rep[i] = i;
            let x: f64 = buckets[i].iter().sum();
            local[i] = if x.abs() < ZERO { 0. } else { x };
        } else {
            rep[i] = rep[p];
            classes[rep[i]].full.beyond += full;
            if !unary {
                classes[rep[i]].visible.beyond += visible;
            }
        }
        path[i] = path[p] + local[i];
    }

    // Pooled masses of observable classes and uniform masses of all endpoints.
    let mut own = vec![0.; n];
    let mut log_weight = vec![0.; n];
    let mut peak = f64::NEG_INFINITY;
    for &i in &live {
        log_weight[i] = classes[i].log_weight(&buckets[i], local[i]);
        own[i] = path[parent(i)] + log_weight[i];
        peak = peak.max(own[i]);
    }
    for &i in &live {
        own[i] = (own[i] - peak).exp();
    }
    let mut pooled = own.clone();
    let max = path.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut uniform: Vec<_> = path.iter().map(|x| (x - max).exp()).collect();
    for i in (1..n).rev() {
        pooled[parent(i)] += pooled[i];
        uniform[parent(i)] += uniform[i];
    }
    let eligible = |i: usize| {
        local[i] > ZERO && uniform[i] > HALF * uniform[0] && pooled[i] > HALF * pooled[0]
    };
    let tip = live
        .iter()
        .copied()
        .rev()
        .find(|&i| eligible(i))
        .unwrap_or(0);
    if tip == 0 || neutral.is_some() {
        return (tip, 0);
    }

    // On each edge, dropping the strongest positive maximally weakens its
    // subtree, and dropping the strongest negative maximally boosts it.
    // The terminal factor is monotone too, pointwise in the traversal fraction.
    let mut changes = Vec::new();
    let mut strongest = vec![0.; n];
    for &i in &live[1..] {
        let xs = &buckets[i];
        let low = xs.iter().copied().fold(0., f64::min);
        let high = xs.iter().copied().fold(0., f64::max);
        strongest[i] = high;
        for w in [low, high] {
            if w == 0. {
                continue;
            }
            let mut rest = xs.clone();
            rest.remove(xs.iter().position(|&x| x == w).unwrap());
            let through = (-w).exp_m1();
            let delta = (classes[i].log_weight(&rest, local[i] - w) - log_weight[i]).exp_m1();
            changes.push(Change {
                node: i,
                through,
                uniform: uniform[i] * through,
                pooled: (pooled[i] - own[i]) * through + own[i] * delta,
            });
        }
    }
    let inside = |i: usize, j: usize| i <= j && j < end[i];
    let mut i = tip;
    while i != 0 {
        if eligible(i)
            && local[i] - strongest[i] > ZERO
            && changes.iter().all(|c| {
                let remains = |mass: &[f64], diff: f64| {
                    let joint = if inside(i, c.node) {
                        diff
                    } else if inside(c.node, i) {
                        mass[i] * c.through
                    } else {
                        0.
                    };
                    mass[i] + joint > HALF * (mass[0] + diff)
                };
                remains(&uniform, c.uniform) && remains(&pooled, c.pooled)
            })
        {
            return (tip, i);
        }
        i = parent(i);
    }
    (tip, 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_integral_for_two_positive_two_negative() {
        let w = 6.0_f64;
        let s = w.exp() + (-w).exp() - 2.;
        let expected = 1. + s / 3. + s * s / 30.;
        assert!((log_average(&[w, -w, w, -w]) - expected.ln()).abs() < 1e-12);
    }

    #[test]
    fn stability_matches_individual_masking() {
        let mut seed = 1207_u32;
        let mut random = |n| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (seed >> 8) % n
        };
        for _ in 0..1000 {
            let count = random(30) + 1;
            let data = Input {
                parents: vec![0, 0, 1, 2, 2, 1, 5, 0, 7, 8, 7],
                sites: (0..count).map(|_| random(10) + 1).collect(),
                weights: (0..count).map(|_| (random(25) as f64 - 12.) / 2.).collect(),
            };
            let (tip, stable) = predict(&data, None);
            let held: Vec<_> = (0..count)
                .map(|i| predict(&data, Some(i as usize)).0)
                .collect();
            let mut v = tip;
            while v != 0 {
                let yes = held.iter().enumerate().all(|(drop, &t)| {
                    let mut a = t;
                    while a != 0 && a != v {
                        a = data.parents[a] as usize;
                    }
                    a == v
                        && data
                            .sites
                            .iter()
                            .enumerate()
                            .filter(|&(j, &i)| j != drop && i as usize == v)
                            .map(|(j, _)| data.weights[j])
                            .sum::<f64>()
                            > ZERO
                });
                if yes {
                    break;
                }
                v = data.parents[v] as usize;
            }
            assert_eq!(stable, v);
        }
    }
}
