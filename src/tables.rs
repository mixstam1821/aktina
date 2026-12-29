//! Reader for the flat binary coefficient files written by `tools/convert_coefficients.py`.

use std::collections::HashMap;

#[derive(Debug, Clone)]
enum Value {
    F64(Vec<f64>),
    I32(Vec<i32>),
    Text(Vec<String>),
}

/// Named arrays, row-major, exactly as stored in the upstream netCDF files.
#[derive(Debug, Clone)]
pub struct Tables(HashMap<String, (Vec<usize>, Value)>);

struct Cursor<'a>(&'a [u8]);

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        if self.0.len() < n {
            return Err("coefficient file is truncated".into());
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    fn u32(&mut self) -> Result<usize, String> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()) as usize)
    }
}

impl Tables {
    pub fn parse(bytes: &[u8]) -> Result<Self, String> {
        let mut c = Cursor(bytes);
        if c.take(8)? != b"AKTINA1\0" {
            return Err("not an aktina coefficient file".into());
        }
        let n = c.u32()?;
        let mut map = HashMap::new();
        for _ in 0..n {
            let len = u16::from_le_bytes(c.take(2)?.try_into().unwrap()) as usize;
            let name = String::from_utf8_lossy(c.take(len)?).into_owned();
            let head = c.take(2)?;
            let (code, ndim) = (head[0], head[1] as usize);
            let dims = (0..ndim).map(|_| c.u32()).collect::<Result<Vec<_>, _>>()?;
            let size = dims
                .iter()
                .try_fold(1usize, |a, &d| a.checked_mul(d))
                .filter(|&s| s <= c.0.len())
                .ok_or("bad array size in coefficient file")?;
            let value = match code {
                0 => Value::F64(
                    c.take(size * 8)?
                        .chunks_exact(8)
                        .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                        .collect(),
                ),
                1 => Value::I32(
                    c.take(size * 4)?
                        .chunks_exact(4)
                        .map(|b| i32::from_le_bytes(b.try_into().unwrap()))
                        .collect(),
                ),
                2 => Value::Text(
                    String::from_utf8_lossy(c.take(size)?).split('\n').map(str::to_owned).collect(),
                ),
                _ => return Err("unknown array type in coefficient file".into()),
            };
            map.insert(name, (dims, value));
        }
        Ok(Self(map))
    }

    pub fn dims(&self, name: &str) -> Result<&[usize], String> {
        self.0.get(name).map(|v| v.0.as_slice()).ok_or_else(|| format!("missing array '{name}'"))
    }
    pub fn f64(&self, name: &str) -> Result<Vec<f64>, String> {
        match self.0.get(name) {
            Some((_, Value::F64(v))) => Ok(v.clone()),
            _ => Err(format!("missing real array '{name}'")),
        }
    }
    pub fn scalar(&self, name: &str) -> Result<f64, String> {
        self.f64(name)?.first().copied().ok_or_else(|| format!("'{name}' is empty"))
    }
    pub fn i32(&self, name: &str) -> Result<Vec<i32>, String> {
        match self.0.get(name) {
            Some((_, Value::I32(v))) => Ok(v.clone()),
            _ => Err(format!("missing integer array '{name}'")),
        }
    }
    pub fn text(&self, name: &str) -> Result<Vec<String>, String> {
        match self.0.get(name) {
            Some((_, Value::Text(v))) => Ok(v.clone()),
            _ => Err(format!("missing text array '{name}'")),
        }
    }
}
