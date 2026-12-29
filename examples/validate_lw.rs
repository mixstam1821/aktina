//! Compare the longwave part with the original Fortran and with line-by-line calculations.
//!
//! `cargo run --release -p aktina --example validate_lw -- <reference dir>`

#![allow(dead_code)] // also included by tests/reference.rs

use aktina::gas_optics::N_BAND_LW;
use aktina::longwave::Longwave;
use aktina::particles::{CloudSpectral, Optics, Phase, Species};
use aktina::tables::Tables;

fn read(dir: &str, f: &str) -> Result<Tables, String> {
    let p = format!("{dir}/{f}");
    Tables::parse(&std::fs::read(&p).map_err(|e| format!("{p}: {e}"))?)
}

/// `rrtmgp_allsky` with clouds and aerosol, one angle, no scattering: largest difference at any level, W m-2.
pub fn allsky(dir: &str) -> Result<f64, String> {
    let mut lw = Longwave::builtin();
    (lw.angles, lw.scattering) = (1, false);
    let t = read(dir, "allsky-lw-g128.bin")?;
    let d = t.dims("p_lay")?.to_vec();
    let (nlay, ncol) = (d[0], d[1]);
    let atype = t.i32("aero_type")?;
    let mut worst = 0.0f64;
    for c in 0..ncol {
        let flip = { let p = t.f64("p_lev")?; p[c] > p[nlay * ncol + c] };
        let col = |n: &str| -> Vec<f64> {
            let a = t.f64(n).unwrap();
            let mut x: Vec<f64> = (0..a.len() / ncol).map(|l| a[l * ncol + c]).collect();
            if flip { x.reverse() }
            x
        };
        let (play, tlay, h2o, o3) = (col("p_lay"), col("t_lay"), col("h2o"), col("o3"));
        let (lwp, iwp, rel, dei, size, mass) = (col("lwp"), col("iwp"), col("rel"), col("dei"), col("aero_size"), col("aero_mass"));
        let ty: Vec<i32> = (0..nlay).map(|l| atype[if flip { nlay - 1 - l } else { l } * ncol + c]).collect();
        let mut vmr = vec![0.0; nlay * lw.gas.gas_names.len()];
        for (g, n) in lw.gas.gas_names.iter().enumerate() {
            let row = &mut vmr[g * nlay..(g + 1) * nlay];
            match n.as_str() {
                "h2o" => row.copy_from_slice(&h2o),
                "o3" => row.copy_from_slice(&o3),
                "co2" => row.fill(348e-6),
                "ch4" => row.fill(1650e-9),
                "n2o" => row.fill(306e-9),
                "n2" => row.fill(0.7808),
                "o2" => row.fill(0.2095),
                _ => {}
            }
        }
        let aer: Vec<[Optics; N_BAND_LW]> = (0..nlay).map(|l| {
            let sp = match ty[l] { 1 => Species::Dust, 3 => Species::Sulfate, _ => return [Optics::default(); N_BAND_LW] };
            let mmr = h2o[l] * (0.018016 / 0.028964);
            let q = (mmr / (1.0 + mmr)).max(1e-7);
            let es = (17.67 * (tlay[l] - 273.16) / (tlay[l] - 29.65)).exp();
            lw.particles.merra(sp, mass[l], size[l], 0.01 * 0.263 * play[l] * q / es).unwrap()
        }).collect();
        let tlev = col("t_lev");
        let (up, dn) = lw.flux_profile(&col("p_lev"), &play, &tlay, &tlev, tlev[nlay], 0.98, &vmr, |l, g| {
            let b = lw.gas.band_of_g[g];
            let mut o = Optics::default();
            if lwp[l] > 0.0 { o += lw.particles.cloud(CloudSpectral::Band, b, Phase::Liquid, lwp[l], rel[l]) }
            if iwp[l] > 0.0 { o += lw.particles.cloud(CloudSpectral::Band, b, Phase::Ice, iwp[l], 0.5 * dei[l]) }
            (o, aer[l][b].t - aer[l][b].ts)
        });
        for (a, b) in up.iter().zip(col("lw_flux_up")).chain(dn.iter().zip(col("lw_flux_dn"))) {
            worst = worst.max((a - b).abs());
        }
    }
    println!("longwave with clouds and aerosol vs RTE+RRTMGP Fortran, every level: largest difference {worst:.2e} W m-2");
    Ok(worst)
}

/// 50 clear profiles against line-by-line fluxes. Returns the mean biases of OLR and surface downwelling flux.
pub fn ckdmip(dir: &str, angles: usize) -> Result<(f64, f64), String> {
    let mut lw = Longwave::builtin();
    lw.angles = angles;
    let t = read(dir, "ckdmip-lw.bin")?;
    let v = |n: &str| t.f64(n).unwrap();
    let (plev, play, tlay, tlev, x, up, dn) = (v("p_lev"), v("p_lay"), v("t_lay"), v("t_lev"), v("vmr"), v("up"), v("dn"));
    let names = t.text("gas")?;
    let (mut bias, mut sq, mut max) = ([0.0; 2], [0.0; 2], [0.0f64; 2]);
    for c in 0..50 {
        let mut vmr = vec![0.0; 54 * lw.gas.gas_names.len()];
        for (g, n) in lw.gas.gas_names.iter().enumerate() {
            if let Some(i) = names.iter().position(|x| x == n) {
                for l in 0..54 {
                    let w = x[c * names.len() * 54 + l];
                    vmr[g * 54 + l] = x[(c * names.len() + i) * 54 + l] / if n == "h2o" { 1.0 - w } else { 1.0 };
                }
            }
        }
        let (a, e) = (c * 54..(c + 1) * 54, c * 55..(c + 1) * 55);
        let tl = &tlev[e.clone()];
        let (u, d) = lw.flux_profile(&plev[e.clone()], &play[a.clone()], &tlay[a], tl, tl[54], 1.0, &vmr, |_, _| (Optics::default(), 0.0));
        for (k, x) in [u[0] - up[e.start], d[54] - dn[e.end - 1]].into_iter().enumerate() {
            bias[k] += x / 50.0;
            sq[k] += x * x / 50.0;
            max[k] = max[k].max(x.abs());
        }
    }
    println!("longwave clear sky vs line-by-line, 50 profiles, {angles} angles: OLR bias {:+.2} rms {:.2} max {:.2}; surface down bias {:+.2} rms {:.2} max {:.2} W m-2",
        bias[0], sq[0].sqrt(), max[0], bias[1], sq[1].sqrt(), max[1]);
    Ok((bias[0], bias[1]))
}

fn main() -> Result<(), String> {
    let dir = std::env::args().nth(1).ok_or("usage: validate_lw <reference dir>")?;
    allsky(&dir)?;
    for n in 1..=4 {
        ckdmip(&dir, n)?;
    }
    Ok(())
}
