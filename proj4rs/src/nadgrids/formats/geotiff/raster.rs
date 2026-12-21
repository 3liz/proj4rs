//!
//! Read raster data from a TIFF image
//!
//! async-tiff (as of 0.4) only reads tiled TIFFs, so both strips and tiles
//! are fetched and decoded here with the public decoders of async-tiff;
//! predictors and byte order are handled locally.
//!

use std::ops::Range;

use async_tiff::ImageFileDirectory;
use async_tiff::decoder::DecoderRegistry;
use async_tiff::reader::{AsyncFileReader, Endianness};
use async_tiff::tags::{PlanarConfiguration, Predictor, SampleFormat};

use crate::errors::{Error, Result};

/// A compressed block of data: a strip or a tile, for one band if planar.
struct Chunk {
    range: Range<u64>,
    band: usize,
    // Position in the image
    x0: usize,
    y0: usize,
    // Encoded size (predictors work on the full encoded width)
    enc_width: usize,
    enc_height: usize,
}

/// Read the full raster as f64 samples.
///
/// The layout follows the planar configuration of the image:
/// `[row][col][sample]` for chunky and `[sample][row][col]` for planar.
pub(super) async fn read_raster<F: AsyncFileReader>(
    reader: &F,
    registry: &DecoderRegistry,
    ifd: &ImageFileDirectory,
    endianness: Endianness,
) -> Result<Vec<f64>> {
    let width = ifd.image_width() as usize;
    let height = ifd.image_height() as usize;
    let samples = ifd.samples_per_pixel() as usize;
    let planar = ifd.planar_configuration() == PlanarConfiguration::Planar;

    // Sample type
    let bits = match ifd.bits_per_sample() {
        [b, rest @ ..] if rest.iter().all(|v| v == b) => *b,
        _ => return Err(Error::InvalidTiffGridFormat("Unsupported sample type")),
    };
    let format = match ifd.sample_format() {
        [] => SampleFormat::Uint,
        [f, rest @ ..] if rest.iter().all(|v| v == f) => *f,
        _ => return Err(Error::InvalidTiffGridFormat("Unsupported sample type")),
    };
    let to_f64: fn(&[u8]) -> f64 = match (format, bits) {
        (SampleFormat::Int, 16) => |b| i16::from_ne_bytes([b[0], b[1]]).into(),
        (SampleFormat::Uint, 16) => |b| u16::from_ne_bytes([b[0], b[1]]).into(),
        (SampleFormat::Int, 32) => |b| i32::from_ne_bytes([b[0], b[1], b[2], b[3]]).into(),
        (SampleFormat::Uint, 32) => |b| u32::from_ne_bytes([b[0], b[1], b[2], b[3]]).into(),
        (SampleFormat::Float, 32) => |b| f32::from_ne_bytes([b[0], b[1], b[2], b[3]]).into(),
        (SampleFormat::Float, 64) => |b| f64::from_ne_bytes(b.try_into().unwrap()),
        _ => return Err(Error::InvalidTiffGridFormat("Unsupported sample type")),
    };
    let bps = bits as usize / 8;

    let compression = ifd.compression();
    let decoder = registry
        .as_ref()
        .get(&compression)
        .ok_or(Error::InvalidTiffGridFormat(
            "Unsupported compression method",
        ))?;

    let predictor = ifd.predictor().unwrap_or(Predictor::None);

    // Samples per chunk
    let chunk_spp = if planar { 1 } else { samples };
    let bands = if planar { samples } else { 1 };

    // Collect chunks
    let mut chunks = Vec::new();
    let mut add_chunks = |offsets: &[u64],
                          counts: &[u64],
                          (cw, ch): (usize, usize),
                          (across, down): (usize, usize)|
     -> Result<()> {
        let per_band = across * down;
        if offsets.len() < per_band * bands || counts.len() < offsets.len() {
            return Err(Error::InvalidTiffGridFormat("Invalid chunk offsets"));
        }
        for band in 0..bands {
            for j in 0..down {
                for i in 0..across {
                    let k = band * per_band + j * across + i;
                    let y0 = j * ch;
                    chunks.push(Chunk {
                        range: offsets[k]..(offsets[k] + counts[k]),
                        band,
                        x0: i * cw,
                        y0,
                        enc_width: cw,
                        // Last strip may be truncated
                        enc_height: if ifd.tile_width().is_some() {
                            ch
                        } else {
                            ch.min(height - y0)
                        },
                    });
                }
            }
        }
        Ok(())
    };

    if let (Some(tw), Some(th), Some(offsets), Some(counts)) = (
        ifd.tile_width(),
        ifd.tile_height(),
        ifd.tile_offsets(),
        ifd.tile_byte_counts(),
    ) {
        let (tw, th) = (tw as usize, th as usize);
        if tw == 0 || th == 0 {
            return Err(Error::InvalidTiffGridFormat("Invalid tile size"));
        }
        add_chunks(
            offsets,
            counts,
            (tw, th),
            (width.div_ceil(tw), height.div_ceil(th)),
        )?;
    } else if let (Some(offsets), Some(counts)) = (ifd.strip_offsets(), ifd.strip_byte_counts()) {
        let rps = (ifd.rows_per_strip().unwrap_or(u32::MAX) as usize).clamp(1, height.max(1));
        add_chunks(offsets, counts, (width, rps), (1, height.div_ceil(rps)))?;
    } else {
        return Err(Error::InvalidTiffGridFormat("No strip or tile data"));
    }

    // Fetch all chunks
    let data = reader
        .get_byte_ranges(chunks.iter().map(|c| c.range.clone()).collect())
        .await?;

    // Decode chunks into the raster
    let mut raster = vec![0u8; width * height * samples * bps];
    let photometric = ifd.photometric_interpretation();

    for (chunk, bytes) in chunks.iter().zip(data) {
        let mut buf = decoder.decode_tile(
            bytes,
            photometric,
            ifd.jpeg_tables(),
            chunk_spp as u16,
            bits,
            ifd.lerc_parameters(),
        )?;

        let row_stride = chunk.enc_width * chunk_spp * bps;
        if buf.len() < row_stride * chunk.enc_height {
            return Err(Error::InvalidTiffGridFormat("Truncated chunk data"));
        }
        buf.truncate(row_stride * chunk.enc_height);

        unpredict(&mut buf, predictor, endianness, row_stride, chunk_spp, bps)?;

        // Copy the valid part of the chunk
        let w = chunk.enc_width.min(width - chunk.x0);
        let h = chunk.enc_height.min(height - chunk.y0);
        for r in 0..h {
            let src = &buf[r * row_stride..][..w * chunk_spp * bps];
            let pos = (chunk.y0 + r) * width + chunk.x0;
            let dst = if planar {
                (chunk.band * width * height + pos) * bps
            } else {
                pos * samples * bps
            };
            raster[dst..][..src.len()].copy_from_slice(src);
        }
    }

    Ok(raster.chunks_exact(bps).map(to_f64).collect())
}

/// Revert predictor and convert samples to native endianness
fn unpredict(
    buf: &mut [u8],
    predictor: Predictor,
    endianness: Endianness,
    row_stride: usize,
    spp: usize,
    bps: usize,
) -> Result<()> {
    match predictor {
        Predictor::None => fix_endianness(buf, endianness, bps),
        Predictor::Horizontal => {
            fix_endianness(buf, endianness, bps);
            let stride = spp * bps;
            for row in buf.chunks_exact_mut(row_stride) {
                for i in (stride..row.len()).step_by(bps) {
                    macro_rules! add {
                        ($t:ty, $n:expr) => {{
                            let v = <$t>::from_ne_bytes(row[i..][..$n].try_into().unwrap());
                            let p =
                                <$t>::from_ne_bytes(row[i - stride..][..$n].try_into().unwrap());
                            row[i..][..$n].copy_from_slice(&v.wrapping_add(p).to_ne_bytes());
                        }};
                    }
                    match bps {
                        1 => row[i] = row[i].wrapping_add(row[i - stride]),
                        2 => add!(u16, 2),
                        4 => add!(u32, 4),
                        8 => add!(u64, 8),
                        _ => return Err(Error::InvalidTiffGridFormat("Unsupported sample size")),
                    }
                }
            }
        }
        Predictor::FloatingPoint => {
            // Bytes are differenced then shuffled by significance (big endian order),
            // independently of the file byte order.
            let mut tmp = vec![0u8; row_stride];
            for row in buf.chunks_exact_mut(row_stride) {
                for i in spp..row.len() {
                    row[i] = row[i].wrapping_add(row[i - spp]);
                }
                let n = row.len() / bps;
                for (i, out) in tmp.chunks_exact_mut(bps).enumerate() {
                    for (b, o) in out.iter_mut().enumerate() {
                        *o = row[b * n + i];
                    }
                    if cfg!(target_endian = "little") {
                        out.reverse();
                    }
                }
                row.copy_from_slice(&tmp);
            }
        }
        _ => return Err(Error::InvalidTiffGridFormat("Unsupported predictor")),
    }
    Ok(())
}

fn fix_endianness(buf: &mut [u8], endianness: Endianness, bps: usize) {
    let native = if cfg!(target_endian = "little") {
        Endianness::LittleEndian
    } else {
        Endianness::BigEndian
    };
    if bps > 1 && endianness != native {
        buf.chunks_exact_mut(bps).for_each(|s| s.reverse());
    }
}
