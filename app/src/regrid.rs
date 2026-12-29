//! Regular grids and first-order conservative remapping between them.

/// Cell centres; latitudes and longitudes in degrees, longitudes in [-180, 180), both ascending.
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    pub lat: Vec<f64>,
    pub lon: Vec<f64>,
}

/// Output places: a grid, or a list of stations.
#[derive(Debug, Clone, PartialEq)]
pub enum Target {
    Grid(Grid),
    Points { names: Vec<String>, lat: Vec<f64>, lon: Vec<f64> },
}

impl Target {
    pub fn len(&self) -> usize {
        match self {
            Target::Grid(g) => g.lat.len() * g.lon.len(),
            Target::Points { lat, .. } => lat.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn at(&self, i: usize) -> (f64, f64) {
        match self {
            Target::Grid(g) => (g.lat[i / g.lon.len()], g.lon[i % g.lon.len()]),
            Target::Points { lat, lon, .. } => (lat[i], lon[i]),
        }
    }
}

pub fn wrap(lon: f64) -> f64 {
    let x = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if x >= 180.0 { -180.0 } else { x }
}

/// Sparse weights: for each output index the input indices and their weights.
#[derive(Debug, Clone, PartialEq)]
pub struct Weights1(Vec<Vec<(usize, f64)>>);

/// Remapping from a source grid (in file order) to the target.
#[derive(Debug, Clone, PartialEq)]
pub struct Remap {
    nlon: usize,
    kind: Kind,
}
#[derive(Debug, Clone, PartialEq)]
enum Kind {
    /// One source cell for each output place.
    Pick(Vec<usize>),
    Conserve(Weights1, Weights1),
}

fn edges(c: &[f64]) -> Vec<(f64, f64)> {
    let n = c.len();
    if n == 1 {
        return vec![(c[0] - 0.5, c[0] + 0.5)];
    }
    (0..n)
        .map(|i| {
            let lo = if i == 0 { c[0] - 0.5 * (c[1] - c[0]) } else { 0.5 * (c[i - 1] + c[i]) };
            let hi = if i + 1 == n { c[i] + 0.5 * (c[i] - c[i - 1]) } else { 0.5 * (c[i] + c[i + 1]) };
            (lo.min(hi), lo.max(hi))
        })
        .collect()
}

fn overlap(src: &[(f64, f64)], dst: &[(f64, f64)], period: Option<f64>, size: impl Fn(f64, f64) -> f64) -> Weights1 {
    Weights1(
        dst.iter()
            .map(|d| {
                let mut w = vec![];
                for (i, s) in src.iter().enumerate() {
                    let shifts: &[f64] = if period.is_some() { &[-1.0, 0.0, 1.0, 2.0] } else { &[0.0] };
                    let mut x = 0.0;
                    for k in shifts {
                        let o = k * period.unwrap_or(0.0);
                        let (a, b) = ((s.0 + o).max(d.0), (s.1 + o).min(d.1));
                        if b > a + 1e-9 {
                            x += size(a, b);
                        }
                    }
                    if x > 0.0 {
                        w.push((i, x));
                    }
                }
                w
            })
            .collect(),
    )
}

impl Remap {
    /// `lat` and `lon` are the source coordinates in file order (any direction, any longitude convention).
    pub fn new(lat: &[f64], lon: &[f64], target: &Target) -> Self {
        let near = |c: &[f64], x: f64, cyclic: bool| {
            let d = |a: f64| if cyclic { wrap(a - x).abs() } else { (a - x).abs() };
            (0..c.len()).min_by(|&i, &j| d(c[i]).total_cmp(&d(c[j]))).unwrap()
        };
        let kind = match target {
            Target::Points { lat: a, lon: o, .. } => Kind::Pick(a.iter().zip(o).map(|(a, o)| near(lat, *a, false) * lon.len() + near(lon, *o, true)).collect()),
            Target::Grid(g) => {
                // The same cells, possibly fewer or in another order: copy instead of averaging.
                let find = |c: &[f64], x: f64, cyclic: bool| {
                    let i = near(c, x, cyclic);
                    let e = if cyclic { wrap(c[i] - x).abs() } else { (c[i] - x).abs() };
                    (e < 1e-4).then_some(i)
                };
                let step = |c: &[f64]| if c.len() > 1 { (c[1] - c[0]).abs() } else { 0.0 };
                let same = (step(lat) - step(&g.lat)).abs() < 1e-4 && (step(lon) - step(&g.lon)).abs() < 1e-4 || g.lat.len() == 1 || g.lon.len() == 1;
                let rows: Option<Vec<_>> = g.lat.iter().map(|x| find(lat, *x, false)).collect();
                let cols: Option<Vec<_>> = g.lon.iter().map(|x| find(lon, *x, true)).collect();
                match (rows, cols) {
                    (Some(r), Some(c)) if same => Kind::Pick(r.iter().flat_map(|r| c.iter().map(move |c| r * lon.len() + c)).collect()),
                    _ => {
                        let cap = |v: Vec<(f64, f64)>| v.into_iter().map(|(a, b)| (a.max(-90.0), b.min(90.0))).collect::<Vec<_>>();
                        let area = |a: f64, b: f64| b.to_radians().sin() - a.to_radians().sin();
                        Kind::Conserve(
                            overlap(&cap(edges(lat)), &cap(edges(&g.lat)), None, area),
                            overlap(&edges(lon), &edges(&g.lon), Some(360.0), |a, b| b - a),
                        )
                    }
                }
            }
        };
        Self { nlon: lon.len(), kind }
    }

    pub fn is_copy(&self) -> bool {
        matches!(self.kind, Kind::Pick(_))
    }

    /// Remap one horizontal field. Missing values are left out of the averages. With `weight`, the result
    /// is the average weighted by a second field (for example cloud fraction).
    pub fn apply(&self, src: &[f32], weight: Option<&[f32]>, out: &mut Vec<f32>) {
        match &self.kind {
            Kind::Pick(ix) => out.extend(ix.iter().map(|&i| src[i])),
            Kind::Conserve(la, lo) => {
                for r in &la.0 {
                    for c in &lo.0 {
                        let (mut s, mut w) = (0.0, 0.0);
                        for &(i, a) in r {
                            for &(j, b) in c {
                                let k = i * self.nlon + j;
                                let x = src[k] as f64;
                                let f = weight.map_or(1.0, |w| w[k] as f64);
                                if !x.is_nan() && f > 0.0 {
                                    s += a * b * f * x;
                                    w += a * b * f;
                                }
                            }
                        }
                        out.push(if w > 0.0 { (s / w) as f32 } else { f32::NAN });
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn axis(a: f64, d: f64, n: usize) -> Vec<f64> {
        (0..n).map(|i| a + d * i as f64).collect()
    }

    #[test]
    fn conserves_the_global_mean() {
        let (la, lo) = (axis(-89.5, 1.0, 180), axis(0.5, 1.0, 360));
        let src: Vec<f32> = (0..180 * 360).map(|i| ((i / 360) as f32 * 0.03).sin() + ((i % 360) as f32 * 0.05).cos()).collect();
        let g = Grid { lat: axis(-90.0, 0.5, 361), lon: axis(-180.0, 0.625, 576) };
        let mut out = vec![];
        Remap::new(&la, &lo, &Target::Grid(g.clone())).apply(&src, None, &mut out);
        let mean = |v: &[f32], lat: &[f64], n: usize| {
            let e = edges(lat);
            let (mut s, mut w) = (0.0, 0.0);
            for (r, (a, b)) in e.iter().enumerate() {
                let x = b.min(90.0).to_radians().sin() - a.max(-90.0).to_radians().sin();
                s += x * v[r * n..(r + 1) * n].iter().map(|x| *x as f64).sum::<f64>();
                w += x * n as f64;
            }
            s / w
        };
        assert!((mean(&src, &la, 360) - mean(&out, &g.lat, 576)).abs() < 1e-6);
    }

    #[test]
    fn subset_flip_and_wrap_are_exact_copies() {
        let (la, lo) = (axis(90.0, -10.0, 19), axis(0.0, 20.0, 18)); // north to south, 0-360
        let src: Vec<f32> = (0..19 * 18).map(|i| i as f32).collect();
        let t = Target::Grid(Grid { lat: vec![-20.0, -10.0], lon: vec![-40.0, -20.0, 0.0, 20.0] });
        let r = Remap::new(&la, &lo, &t);
        assert!(r.is_copy());
        let mut out = vec![];
        r.apply(&src, None, &mut out);
        assert_eq!(out[..4], [(11 * 18 + 16) as f32, (11 * 18 + 17) as f32, (11 * 18) as f32, (11 * 18 + 1) as f32]);
        let p = Target::Points { names: vec!["a".into()], lat: vec![38.0], lon: vec![359.0] };
        let mut out = vec![];
        Remap::new(&la, &lo, &p).apply(&src, None, &mut out);
        assert_eq!(out, [(5 * 18) as f32]);
    }

    #[test]
    fn weighted_mean_ignores_missing() {
        let t = Target::Grid(Grid { lat: vec![0.0, 2.0], lon: vec![0.0, 2.0] });
        let r = Remap::new(&[-0.5, 0.5, 1.5, 2.5], &[-0.5, 0.5, 1.5, 2.5], &t);
        let mut v = vec![1.0f32; 16];
        let mut w = vec![1.0f32; 16];
        (v[0], v[1], w[1]) = (f32::NAN, 5.0, 3.0);
        let mut out = vec![];
        r.apply(&v, Some(&w), &mut out);
        assert!((out[0] - (5.0 * 3.0 + 2.0) / 5.0).abs() < 1e-3, "{}", out[0]);
    }
}
