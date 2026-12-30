// A second implementation of the global enclosure. Compile with
// rustc -O -C overflow-checks=yes recheck.rs
// The parameter and local proofs are also checked independently by parameters.py.
// This implementation uses grids 3*2^k, explicitly repeats the starting
// pair, and considers predecessors in order of path price, not gap size.
use std::{env, fs};
const U: i128 = 10_000_000_000;
const A: i128 = 1_000_000_000_000_000;
const BIG: u32 = 200_000_000;
fn ceil(a: i128, b: i128) -> i128 {
    (a + b - 1) / b
}
fn bounds(j: usize, m: usize, z: i128) -> (i128, i128) {
    // Alternating series in w=z*(j/m)^2. The real z is encoded in units U.
    let d = (m * m) as i128;
    let v = (j * j) as i128;
    let (wl, wh) = (z * v * A / (d * U), ceil(z * v * A, d * U));
    let (mut l, mut h) = (v * A / d, ceil(v * A, d));
    let (mut bottom, mut top) = (l, h);
    for i in 1..=11 {
        let den = (2 * i + 1) * (2 * i + 2) * A;
        l = l * wl / den;
        h = ceil(h * wh, den);
        if i % 2 == 0 {
            bottom += l;
            top += h
        } else {
            bottom -= h;
            if i != 11 {
                top -= l
            }
        }
    }
    (bottom, top)
}
struct Law {
    tab: Vec<i128>,
    goal: i128,
    m: usize,
}
impl Law {
    fn new(m: usize, z0: i128, z1: i128) -> Self {
        assert!(z0 >= 0 && z1 >= z0 && z1 <= 3 * U && m <= 50000);
        let tab = (0..=3 * m / 2).map(|j| bounds(j, m, z0).1).collect();
        Self {
            m,
            tab,
            goal: 3 * bounds(1, 1, z1).0,
        }
    }
    #[inline]
    fn allow(&self, a: usize, b: usize, c: usize) -> bool {
        let (a, b, c) = (a + 1, b + 1, c + 1);
        if (a + b + c) * 2 >= 3 * self.m {
            return true;
        }
        let t = &self.tab;
        t[a] + t[b] + t[c] + t[a + b] + t[b + c] + t[a + b + c] >= self.goal
    }
}
#[derive(Clone, Copy)]
struct Edge {
    x: usize,
    y: usize,
    dist: [u32; 2],
}
impl Edge {
    fn at(x: usize, y: usize) -> Self {
        Self {
            x,
            y,
            dist: [BIG, BIG],
        }
    }
}
type Buckets = Vec<Vec<(u32, usize)>>;
fn sweep(src: &[Edge], dst: &mut [Edge], dir: usize, law: &Law, bins: &mut Buckets) {
    let mut touched = Vec::new();
    for e in src {
        if e.dist[dir] == BIG {
            continue;
        }
        let (a, b) = if dir == 0 { (e.x, e.y) } else { (e.y, e.x) };
        if bins[b].is_empty() {
            touched.push(b)
        }
        // Charge the departing first gap on a forward step.
        // In reverse the entering first gap will be charged below.
        bins[b].push((e.dist[dir] + if dir == 0 { a as u32 } else { 0 }, a));
    }
    for &b in &touched {
        bins[b].sort_unstable()
    }
    for e in dst {
        let (b, c) = if dir == 0 { (e.x, e.y) } else { (e.y, e.x) };
        for &(price, a) in &bins[b] {
            if law.allow(a, b, c) {
                e.dist[dir] = price + if dir == 1 { c as u32 } else { 0 };
                break;
            }
        }
    }
    for b in touched {
        bins[b].clear()
    }
}
struct Input {
    n: usize,
    z0: i128,
    z1: i128,
    lim: i128,
    patterns: Vec<Vec<i128>>,
}
#[derive(Default)]
struct Count {
    nodes: usize,
    edges: usize,
    local: usize,
    largest: usize,
}
struct Run {
    input: Input,
    laws: Vec<Law>,
    buckets: Buckets,
    c: Count,
}
impl Run {
    fn local(&self, layers: &[Vec<Edge>], m: usize) -> bool {
        self.input.patterns.iter().any(|refp| {
            let close = |g: usize, v: i128| {
                let a = g as i128;
                // Radius .009, strictly within the certified .01.
                a * U >= (v + 2 - U * 9 / 1000) * m as i128
                    && (a + 1) * U <= (v - 2 + U * 9 / 1000) * m as i128
            };
            (0..self.input.n).all(|k| layers[k].iter().all(|e| close(e.x, refp[k])))
        })
    }
    fn grow(&mut self, old: &[Vec<Edge>], depth: usize, side: i32) {
        let m = 3 << depth;
        let n = self.input.n;
        if depth == self.laws.len() {
            self.laws.push(Law::new(m, self.input.z0, self.input.z1));
            self.buckets.resize_with(m, Vec::new);
        }
        let rate = if depth == 0 { 3 } else { 2 };
        let s = old[0][0];
        for p in s.x * rate..(s.x + 1) * rate {
            for q in s.y * rate..(s.y + 1) * rate {
                if p > q {
                    continue;
                }
                if n == 13 && side == 0 && m == 96 {
                    self.visit(old, depth, rate, p, q, -1);
                    self.visit(old, depth, rate, p, q, 1);
                } else {
                    self.visit(old, depth, rate, p, q, side);
                }
            }
        }
    }
    fn visit(
        &mut self,
        old: &[Vec<Edge>],
        depth: usize,
        rate: usize,
        p: usize,
        q: usize,
        side: i32,
    ) {
        let n = self.input.n;
        let law = &self.laws[depth];
        let m = law.m;
        self.c.nodes += 1;
        self.c.largest = self.c.largest.max(m);
        let mut w: Vec<Vec<Edge>> = Vec::with_capacity(n + 1);
        let in_range = |k: usize, g: usize| -> bool {
            match k {
                0 => g == p,
                1 => g == q,
                4 if side < 0 => g * 5 <= 3 * m,
                4 if side > 0 => (g + 1) * 5 >= 3 * m,
                _ => true,
            }
        };
        for k in 0..=n {
            let mut next = Vec::new();
            for e in &old[k] {
                for x in (e.x * rate)..((e.x + 1) * rate) {
                    if !in_range(k % n, x) {
                        continue;
                    }
                    for y in (e.y * rate)..((e.y + 1) * rate) {
                        if !in_range((k + 1) % n, y) {
                            continue;
                        }
                        if x + y + 2 < p + q {
                            continue;
                        }
                        if k != n && k != 0 && n >= 7 && 5 * (x + y + 2) < m {
                            continue;
                        }
                        next.push(Edge::at(x, y));
                    }
                }
            }
            if next.is_empty() {
                return;
            }
            self.c.edges += next.len();
            if k == 0 {
                next[0].dist[0] = 0
            } else {
                sweep(&w[k - 1], &mut next, 0, law, &mut self.buckets)
            }
            next.retain(|e| e.dist[0] < BIG);
            if next.is_empty() {
                return;
            }
            w.push(next);
        }
        assert_eq!(w[0].len(), 1);
        assert_eq!(w[n].len(), 1);
        let budget = (self.input.lim * m as i128 / U) as u32;
        if w[n][0].dist[0] > budget {
            return;
        }
        w[n][0].dist[1] = 0;
        for i in (0..n).rev() {
            let (left, right) = w.split_at_mut(i + 1);
            sweep(&right[0], &mut left[i], 1, law, &mut self.buckets);
            left[i].retain(|e| e.dist[0] + e.dist[1] <= budget);
            assert!(!left[i].is_empty());
        }
        assert_eq!(w[0][0].dist[1], w[n][0].dist[0]);
        if self.local(&w, m) {
            self.c.local += 1
        } else {
            self.grow(&w, depth + 1, side)
        }
    }
    fn finite(mut self) {
        let n = self.input.n;
        self.grow(&vec![vec![Edge::at(0, 0)]; n + 1], 0, 0);
        let v = self.c;
        println!(
            "SECOND n={} grid={} nodes={} edges={} local={}",
            n, v.largest, v.nodes, v.edges, v.local
        );
    }
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let s = fs::read_to_string(&args[1]).unwrap();
    let mut data = s.split_whitespace().map(|x| x.parse::<i128>().unwrap());
    let mut cases = 0;
    while let Some(n) = data.next() {
        let n = n as usize;
        let mut val = || data.next().unwrap();
        let (z0, z1, lim, k) = (val(), val(), val(), val());
        let patterns = (0..k).map(|_| (0..n).map(|_| val()).collect()).collect();
        if args.len() > 2 && !args[2..].iter().any(|t| t == &n.to_string()) {
            continue;
        }
        assert!((5..61).contains(&n));
        {
            let input = Input {
                n,
                z0,
                z1,
                lim,
                patterns,
            };
            Run {
                input,
                laws: vec![],
                buckets: vec![],
                c: Count::default(),
            }
            .finite()
        }
        cases += 1;
    }
    assert!(cases > 0);
    if args.len() == 2 {
        assert_eq!(cases, 37)
    }
}
