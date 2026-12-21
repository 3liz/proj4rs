//!
//! Read grid from GeoTiff
//!
//! Inspired from the original PROJ tiff grid support handling
//!
//! Original copyright notice and permission:
//!
//! Copyright (c) 2000, Frank Warmerdam <warmerdam@pobox.com>
//! Copyright (c) 2019, Even Rouault, <even.rouault at spatialys.com>
//!
//! Permission is hereby granted, free of charge, to any person obtaining a
//! copy of this software and associated documentation files (the "Software"),
//! to deal in the Software without restriction, including without limitation
//! the rights to use, copy, modify, merge, publish, distribute, sublicense,
//! and/or sell copies of the Software, and to permit persons to whom the
//! Software is furnished to do so, subject to the following conditions:
//!
//! The grid generation is fully asynchronous and works with any
//! [`AsyncFileReader`]; the synchronous entry point [`read_tiff`] loads
//! the whole stream in memory and drives the async reader with [`block_on`].
//!

use std::future::Future;
use std::io::Read;
use std::ops::Range;

use async_tiff::ImageFileDirectory;
use async_tiff::decoder::DecoderRegistry;
use async_tiff::error::{AsyncTiffError, AsyncTiffResult};
use async_tiff::metadata::TiffMetadataReader;
use async_tiff::reader::{AsyncFileReader, Endianness};
use async_tiff::tags::{Compression, PhotometricInterpretation, PlanarConfiguration};
use bytes::Bytes;

use crate::errors::{Error, Result};
use crate::log;
use crate::math::consts::SEC_TO_RAD;
use crate::nadgrids::grid::{Grid, GridId, Lp, REL_TOLERANCE_HGRIDSHIFT};
use crate::nadgrids::{Catalog, header::Header};

mod raster;

use raster::read_raster;

const DEG_TO_RAD: f64 = 1.0f64.to_radians();

pub(super) fn is_tiff<const N: usize>(size: usize, hdr: Header<N>) -> bool {
    // Test combinations of signature for ClassicTIFF/BigTIFF little/big endian
    size >= 4
        && (((hdr.get_u8(0) == b'I' && hdr.get_u8(1) == b'I')
            || (hdr.get_u8(0) == b'M' && hdr.get_u8(1) == b'M'))
            && ((hdr.get_u8(2) == 0x2a && hdr.get_u8(3) == 0)
                || (hdr.get_u8(3) == 0x2a && hdr.get_u8(2) == 0)
                || (hdr.get_u8(2) == 0x2b && hdr.get_u8(3) == 0)
                || (hdr.get_u8(3) == 0x2b && hdr.get_u8(2) == 0)))
}

// =================
// Sync bridge
// =================

/// In-memory [`AsyncFileReader`]: every request resolves immediately.
#[derive(Debug)]
struct MemReader(Bytes);

#[cfg_attr(target_arch = "wasm32", async_trait::async_trait(?Send))]
#[cfg_attr(not(target_arch = "wasm32"), async_trait::async_trait)]
impl AsyncFileReader for MemReader {
    async fn get_bytes(&self, range: Range<u64>) -> AsyncTiffResult<Bytes> {
        let len = self.0.len() as u64;
        if range.start > range.end || range.end > len {
            return Err(AsyncTiffError::EndOfFile(
                range.end.saturating_sub(range.start),
                len.saturating_sub(range.start),
            ));
        }
        Ok(self.0.slice(range.start as usize..range.end as usize))
    }
}

/// Minimal executor: run a future to completion on the current thread.
///
/// With [`MemReader`] the future never returns `Pending`, so this never
/// parks; parking only happens with readers doing real asynchronous I/O.
fn block_on<F: Future>(fut: F) -> F::Output {
    use std::sync::Arc;
    use std::task::{Context, Poll, Wake, Waker};
    use std::thread::{self, Thread};

    struct ThreadWaker(Thread);

    impl Wake for ThreadWaker {
        fn wake(self: Arc<Self>) {
            self.0.unpark();
        }
        fn wake_by_ref(self: &Arc<Self>) {
            self.0.unpark();
        }
    }

    let waker = Waker::from(Arc::new(ThreadWaker(thread::current())));
    let mut cx = Context::from_waker(&waker);
    let mut fut = std::pin::pin!(fut);
    loop {
        match fut.as_mut().poll(&mut cx) {
            Poll::Ready(v) => return v,
            Poll::Pending => thread::park(),
        }
    }
}

/// GeoTiff reader (synchronous API)
pub(super) fn read_tiff<R: Read>(catalog: &Catalog, key: &str, read: &mut R) -> Result<()> {
    let mut buf = Vec::new();
    read.read_to_end(&mut buf)?;
    block_on(read_tiff_async(catalog, key, &MemReader(Bytes::from(buf))))
}

/// GeoTiff reader (asynchronous API)
pub(crate) async fn read_tiff_async<F: AsyncFileReader>(
    catalog: &Catalog,
    key: &str,
    reader: &F,
) -> Result<()> {
    let mut metadata_reader = TiffMetadataReader::try_open(reader).await?;
    let endianness = metadata_reader.endianness();
    let ifds = metadata_reader.read_all_ifds(reader).await?;

    let registry = DecoderRegistry::default();
    for (ifd_index, ifd) in ifds.iter().enumerate() {
        read_tiff_grid(
            catalog,
            key,
            reader,
            &registry,
            ifd,
            endianness,
            ifd_index as u32,
        )
        .await?;
    }
    Ok(())
}

// =================
// Grid
// =================

async fn read_tiff_grid<F: AsyncFileReader>(
    catalog: &Catalog,
    key: &str,
    reader: &F,
    registry: &DecoderRegistry,
    ifd: &ImageFileDirectory,
    endianness: Endianness,
    ifd_index: u32,
) -> Result<()> {
    log::debug!("Reading TIFF Grid index {ifd_index} a {key}");

    // Skip reduced resolution images (overviews) and masks
    const FILETYPE_REDUCEDIMAGE: u32 = 0x1;
    const FILETYPE_MASK: u32 = 0x4;
    if let Some(v) = ifd.new_subfile_type()
        && v & (FILETYPE_REDUCEDIMAGE | FILETYPE_MASK) != 0
    {
        log::debug!("Skipping IFD {ifd_index}: reduced resolution or mask image");
        return Ok(());
    }

    // Make sure that we have at least two samples per pixels
    let samples = ifd.samples_per_pixel() as usize;
    if samples < 2 {
        if ifd_index == 0 {
            return Err(Error::InvalidTiffGridFormat("No enough samples"));
        } else {
            // Skip that image
            log::debug!("Skipping IFD {ifd_index} because it has no enough samples");
            return Ok(());
        }
    }

    // Check accepted photometric value
    if ifd.photometric_interpretation() != PhotometricInterpretation::BlackIsZero {
        return Err(Error::InvalidTiffGridFormat(
            "Unsupported Photometric value",
        ));
    }

    // Wed don't want old JPEG
    if ifd.compression() == Compression::JPEG {
        return Err(Error::InvalidTiffGridFormat(
            "Unsupported compression method",
        ));
    }

    // Get geokeys
    let Some(geokeys) = ifd.geo_key_directory() else {
        return Err(Error::InvalidTiffGridFormat("No GeoKeys tag"));
    };

    const MODEL_TYPE_PROJECTED: u16 = 1;
    const MODEL_TYPE_GEOGRAPHIC: u16 = 2;
    const RASTER_PIXEL_IS_AREA: u16 = 1;

    let is_geographic = match geokeys.model_type {
        None | Some(MODEL_TYPE_GEOGRAPHIC) => true,
        Some(MODEL_TYPE_PROJECTED) => false,
        Some(_) => {
            return Err(Error::InvalidTiffGridFormat(
                "Unsupported GTModelTypeGeoKey",
            ));
        }
    };
    let pixel_is_area = geokeys.raster_type == Some(RASTER_PIXEL_IS_AREA);

    let mut hres;
    let mut vres;
    let mut west;
    let mut north;

    if let Some(matrix) = ifd.model_transformation()
        && matrix.len() == 16
    {
        if matrix[1] != 0. || matrix[4] != 0. {
            return Err(Error::InvalidTiffGridFormat(
                "Rotational terms not supported in GeoTransformationMatrix",
            ));
        }
        hres = matrix[0];
        vres = -matrix[5]; // negation to simulate GeoPixelScale convention
        west = matrix[3];
        north = matrix[7];
    } else {
        match ifd.model_pixel_scale() {
            None => {
                return Err(Error::InvalidTiffGridFormat("No GeoPixelScale tag"));
            }
            Some(v) if v.len() != 3 => {
                return Err(Error::InvalidTiffGridFormat("Invalid GeoPixelScale size"));
            }
            Some(v) => {
                hres = v[0];
                vres = v[1];
            }
        }

        match ifd.model_tiepoint() {
            None => {
                return Err(Error::InvalidTiffGridFormat("No GeoTiePoints tag"));
            }
            Some(v) if v.len() != 6 => {
                return Err(Error::InvalidTiffGridFormat("Invalid GeoTiePoints size"));
            }
            Some(v) => {
                west = v[3] - v[0] * hres;
                north = v[4] + v[1] * vres;
            }
        }
    }

    let (rowsize, nrows) = (ifd.image_width() as usize, ifd.image_height() as usize);

    if pixel_is_area {
        west += 0.5 * hres;
        north -= 0.5 * vres;
    }

    let mut south = north - vres * ((nrows - 1) as f64);
    let mut east = west + hres * ((rowsize - 1) as f64);
    let bottom_up = vres < 0.;

    if bottom_up {
        (north, south) = (south, north);
    }

    vres = vres.abs();

    if is_geographic {
        west = west.to_radians();
        north = north.to_radians();
        east = east.to_radians();
        south = south.to_radians();
        hres = hres.to_radians();
        vres = vres.to_radians();
    }

    // Read GDAL metadata
    let metadata = Metadata::parse(ifd.gdal_metadata().unwrap_or_default().trim())?;

    if metadata.lat_sample_idx as usize >= samples || metadata.lon_sample_idx as usize >= samples {
        return Err(Error::InvalidTiffGridFormat("Invalid sample index"));
    }

    // Samples layout: band interleaved (planar) or pixel interleaved (chunky)
    let planar = ifd.planar_configuration() == PlanarConfiguration::Planar;

    // Read grid data
    let raster = read_raster(reader, registry, ifd, endianness).await?;

    // All non-TIFF grids have the first rows in the file being the one
    // corresponding to the southern-most row. In GeoTIFF, the convention is
    // *generally* different (when m_bottomUp == false), TIFF being an
    // image-oriented image. If m_bottomUp == true, then we had GeoTIFF hints
    // that the first row of the image is the southern-most
    let gcount = nrows * rowsize;
    let lat_sample = metadata.lat_sample_idx as usize;
    let lon_sample = metadata.lon_sample_idx as usize;

    // Index of sample `s` for grid node `i`
    let index = |i: usize, s: usize| {
        if planar {
            // Samples are stored band after band
            s * gcount + i
        } else {
            // Samples are interleaved for each node
            i * samples + s
        }
    };

    let unit_factor = metadata.unit_factor;
    let node = |i: usize| Lp {
        lam: raster[index(i, lon_sample)] * unit_factor,
        phi: raster[index(i, lat_sample)] * unit_factor,
    };

    let mut cvs: Vec<Lp> = if !bottom_up {
        // Follow NTv2 convention (southern-most is first row)
        // NOTE: rows are reversed
        (0..gcount).rev().map(node).collect()
    } else {
        (0..gcount).map(node).collect()
    };
    drop(raster);

    // Apply scale

    if let Some((scale, offset)) = metadata.lon_adf_scale {
        let offset = offset * metadata.unit_factor;
        for v in cvs.iter_mut() {
            v.lam = v.lam * scale + offset;
        }
    }

    if let Some((scale, offset)) = metadata.lat_adf_scale {
        let offset = offset * metadata.unit_factor;
        for v in cvs.iter_mut() {
            v.phi = v.phi * scale + offset;
        }
    }

    // Positive east
    if !metadata.positive_east {
        for v in cvs.iter_mut() {
            v.lam = -v.lam;
        }
    }

    // In proj4, rows are stored in reverse order
    if !bottom_up {
        for i in 0..nrows {
            let offs = i * rowsize;
            cvs[offs..(offs + rowsize)].reverse();
        }
    }

    // Lower left corner
    let ll = Lp {
        lam: west,
        phi: south,
    };

    // Upper rigth corner
    let ur = Lp {
        lam: east,
        phi: north,
    };

    let del = Lp {
        lam: hres,
        phi: vres,
    };

    // Size limit
    let lim = Lp {
        lam: rowsize as f64,
        phi: nrows as f64,
    };

    let epsilon = (del.lam.abs() + del.phi.abs()) * REL_TOLERANCE_HGRIDSHIFT;

    // Subgrid hierarchy: parents are always defined before their children
    // (see https://github.com/OSGeo/PROJ-data/blob/master/grid_tools/README.md)
    let lineage = metadata.parent_grid_name.unwrap_or_else(GridId::root);

    let id = metadata
        .grid_name
        .unwrap_or_else(|| GridId::from((0u32, ifd_index)));

    catalog.add_grid(
        key.into(),
        Grid {
            id,
            lineage,
            ll,
            ur,
            del,
            lim,
            epsilon,
            cvs: cvs.into_boxed_slice(),
            is_geographic,
        },
    )
}

// =================
// GDAL Metadata
// =================

struct SampleMeta {
    t: Descr,
    offset: u16,
    adf_scale: Option<f64>,
    adf_offset: Option<f64>,
    positive_east: bool,
}

impl SampleMeta {
    fn new(t: Descr, offset: u16) -> Self {
        Self {
            t,
            offset,
            adf_scale: None,
            adf_offset: None,
            positive_east: true,
        }
    }

    fn adf_scale(&self) -> Option<(f64, f64)> {
        match (self.adf_scale, self.adf_offset) {
            (None, None) => None,
            (Some(scale), None) => Some((scale, 0.)),
            (None, Some(offset)) => Some((1.0, offset)),
            (Some(scale), Some(offset)) => Some((scale, offset)),
        }
    }
}

#[derive(Default)]
struct Metadata {
    grid_name: Option<GridId>,
    parent_grid_name: Option<GridId>,
    unit_factor: f64,
    lon_sample_idx: u16,
    lat_sample_idx: u16,
    lon_adf_scale: Option<(f64, f64)>,
    lat_adf_scale: Option<(f64, f64)>,
    positive_east: bool,
}

#[derive(PartialEq, Copy, Clone)]
enum UnitType {
    ArcSecond,
    Radian,
    Degree,
}

#[derive(PartialEq)]
enum Descr {
    Lat,
    Lon,
}

impl UnitType {
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "arc-second" | "arc-second per year" => Ok(Self::ArcSecond),
            "radian" => Ok(Self::Radian),
            "degree" => Ok(Self::Degree),
            _ => Err(Error::InvalidTiffGridFormat("Unsupported unit")),
        }
    }
}

impl Metadata {
    fn parse_attributs(attr_str: &str) -> Option<(&str, Option<&str>, Option<&str>)> {
        let mut sample = None;
        let mut role = None;
        let mut name = None;
        for attr in attr_str.split_ascii_whitespace() {
            if let Some((attr, value)) = attr.split_once("=") {
                let value = value.trim_matches('\"');
                match attr {
                    "name" => name = Some(value),
                    "sample" => sample = Some(value),
                    "role" => role = Some(value),
                    _ => continue,
                }
            }
        }
        name.map(|name| (name, sample, role))
    }

    fn parse(md: &str) -> Result<Self> {
        let mut units: Option<UnitType> = None;
        let mut grid_name = None;
        let mut parent_grid_name = None;
        let mut sample0 = SampleMeta::new(Descr::Lat, 0);
        let mut sample1 = SampleMeta::new(Descr::Lon, 1);

        fn parse_f64(s: &str) -> Result<f64> {
            use crate::parse::FromStr;
            f64::from_str(s).map_err(|_| Error::InvalidTiffGridFormat("f64 Parse error"))
        }

        if !md.is_empty() {
            log::debug!("Found GDAL Metadata '{md}'");

            // GDAL metadata is XML format
            md.strip_prefix("<GDALMetadata>")
                .and_then(|s| s.strip_suffix("</GDALMetadata>"))
                .unwrap_or_default()
                .split("<Item ")
                .try_for_each(|item| {
                    if let Some((attrs, value)) = item
                        .trim()
                        .strip_suffix("</Item>")
                        .and_then(|s| s.split_once(">"))
                    {
                        let value = value.trim();
                        match Self::parse_attributs(attrs) {
                            Some(("UNITTYPE", Some("0" | "1"), Some("unittype"))) => {
                                let unittype = UnitType::from_str(value)?;
                                match units {
                                    Some(units) => {
                                        if units != unittype {
                                            return Err(Error::InvalidTiffGridFormat(
                                                "Samples have different units",
                                            ));
                                        }
                                    }
                                    None => units = Some(unittype),
                                }
                            }
                            Some(("DESCRIPTION", Some(sample), Some("description"))) => {
                                match sample {
                                    "0" => match value {
                                        "latitude_offset" => sample0.t = Descr::Lat,
                                        "longitude_offset" => sample0.t = Descr::Lon,
                                        _ => {
                                            return Err(Error::InvalidTiffGridFormat(
                                                "Unexpected offset type for sample 0",
                                            ));
                                        }
                                    },
                                    "1" => match value {
                                        "latitude_offset" => sample1.t = Descr::Lat,
                                        "longitude_offset" => sample1.t = Descr::Lon,
                                        _ => {
                                            return Err(Error::InvalidTiffGridFormat(
                                                "Unexpected offset type for sample 1",
                                            ));
                                        }
                                    },
                                    _ => {}
                                }
                            }
                            Some(("positive_value", Some(sample), _)) => match sample {
                                "0" => sample0.positive_east = value == "east",
                                "1" => sample1.positive_east = value == "east",
                                _ => {}
                            },
                            Some((_, Some(sample), Some("scale"))) => match sample {
                                "0" => sample0.adf_scale = Some(parse_f64(value)?),
                                "1" => sample1.adf_scale = Some(parse_f64(value)?),
                                _ => {}
                            },
                            Some((_, Some(sample), Some("offset"))) => match sample {
                                "0" => sample0.adf_offset = Some(parse_f64(value)?),
                                "1" => sample1.adf_offset = Some(parse_f64(value)?),
                                _ => {}
                            },
                            Some(("grid_name", _, _)) => {
                                grid_name = Some(GridId::from(value.as_bytes()));
                            }
                            Some(("parent_grid_name", _, _)) => {
                                parent_grid_name = Some(GridId::from(value.as_bytes()));
                            }
                            _ => {}
                        }
                    }
                    Ok(())
                })?
        }

        if sample0.t == sample1.t {
            return Err(Error::InvalidTiffGridFormat("Incoherent sample indexes"));
        }

        let (lon_sample, lat_sample) = if sample0.t == Descr::Lon {
            (sample0, sample1)
        } else {
            (sample1, sample0)
        };

        Ok(Self {
            grid_name,
            parent_grid_name,
            unit_factor: units
                .map(|units| match units {
                    UnitType::ArcSecond => SEC_TO_RAD,
                    UnitType::Radian => 1.,
                    UnitType::Degree => DEG_TO_RAD,
                })
                .unwrap_or(SEC_TO_RAD),
            lon_sample_idx: lon_sample.offset,
            lat_sample_idx: lat_sample.offset,
            lon_adf_scale: lon_sample.adf_scale(),
            lat_adf_scale: lat_sample.adf_scale(),
            positive_east: lon_sample.positive_east,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nadgrids::Catalog;
    use crate::tests::setup;
    use std::env;
    use std::fs::File;
    use std::io::BufReader;
    use std::path::Path;

    macro_rules! fixture {
        ($name:expr) => {
            Path::new(&env::var("CARGO_MANIFEST_DIR").unwrap())
                .join("fixtures")
                .as_path()
                .join($name)
                .as_path()
        };
    }

    macro_rules! load_tiff {
        ($cat:expr, $name:expr) => {
            // Use a BufReader or efficiency
            let file = File::open(fixture!($name)).unwrap();
            let mut read = BufReader::new(file);
            read_tiff($cat, $name, &mut read).unwrap();
        };
    }

    #[test]
    fn tiff_gdal_metadata() {
        let md = Metadata::parse(concat!(
            r#"<GDALMetadata>"#,
            r#"<Item name="area_of_use">Spain - Catalonia</Item>"#,
            r#"<Item name="grid_name">0INT2GRS</Item>"#,
            r#"<Item name="target_crs_epsg_code">4258</Item>"#,
            r#"<Item name="TYPE">HORIZONTAL_OFFSET</Item>"#,
            r#"<Item name="UNITTYPE" sample="0" role="unittype">arc-second</Item>"#,
            r#"<Item name="DESCRIPTION" sample="0" role="description">latitude_offset</Item>"#,
            r#"<Item name="positive_value" sample="1">east</Item>"#,
            r#"<Item name="UNITTYPE" sample="1" role="unittype">arc-second</Item>"#,
            r#"<Item name="DESCRIPTION" sample="1" role="description">longitude_offset</Item>"#,
            r#"</GDALMetadata>"#,
        ))
        .expect("Failed to parse GDAL metadata");

        assert_eq!(md.grid_name, Some(GridId::from("0INT2GRS".as_bytes())));
        assert_eq!(md.grid_name.unwrap().as_str(), "0INT2GRS");
        assert_eq!(md.parent_grid_name, None);
        assert_eq!(md.unit_factor, SEC_TO_RAD);
        assert_eq!(md.lon_sample_idx, 1);
        assert_eq!(md.lat_sample_idx, 0);
        assert_eq!(md.lon_adf_scale, None);
        assert_eq!(md.lat_adf_scale, None);
        assert!(md.positive_east);
    }

    #[test]
    fn tiff_pixel_interleaved() {
        // Regression: pixel interleaved (chunky) grids must be supported and
        // give the same grid as band interleaved (planar) ones.
        //
        // es_cat_icgc_100800401_pixel.tif was created with:
        // gdal_translate -co INTERLEAVE=PIXEL -co COMPRESS=DEFLATE -co PREDICTOR=3 \
        //    es_cat_icgc_100800401.tif es_cat_icgc_100800401_pixel.tif
        setup();

        let catalog = Catalog::default();
        load_tiff!(&catalog, "es_cat_icgc_100800401.tif");
        load_tiff!(&catalog, "es_cat_icgc_100800401_pixel.tif");

        let planar = catalog
            .find("es_cat_icgc_100800401.tif")
            .unwrap()
            .next()
            .unwrap();
        let chunky = catalog
            .find("es_cat_icgc_100800401_pixel.tif")
            .unwrap()
            .next()
            .unwrap();

        assert_eq!(chunky.cvs.len(), planar.cvs.len());
        for (i, (c, p)) in chunky.cvs.iter().zip(planar.cvs.iter()).enumerate() {
            assert_eq!((c.lam, c.phi), (p.lam, p.phi), "node {i}");
        }
    }

    #[test]
    fn tiff_layout_variants() {
        // Tiled, big endian and predictor variants must give the same grid
        // as the reference (stripped, planar, little endian, float predictor) one.
        //
        // Variants are derived from es_cat_icgc_100800401.tif with
        // fixtures/make_tiff_variants.py:
        // - _tiled_planar: tiled 16x16 (partial edge tiles), band interleaved,
        //   deflate + floating point predictor (image-tiff#403 case)
        // - _tiled_be: tiled 16x16, pixel interleaved, big endian, uncompressed
        // - _strips_pred2_be: 5 rows per strip (truncated last strip), pixel interleaved,
        //   big endian, deflate + horizontal predictor
        setup();

        let catalog = Catalog::default();
        load_tiff!(&catalog, "es_cat_icgc_100800401.tif");
        let reference = catalog
            .find("es_cat_icgc_100800401.tif")
            .unwrap()
            .next()
            .unwrap();

        for name in [
            "es_cat_icgc_100800401_tiled_planar.tif",
            "es_cat_icgc_100800401_tiled_be.tif",
            "es_cat_icgc_100800401_strips_pred2_be.tif",
        ] {
            load_tiff!(&catalog, name);
            let grid = catalog.find(name).unwrap().next().unwrap();
            assert_eq!(grid.cvs.len(), reference.cvs.len(), "{name}");
            assert_eq!(
                (grid.ll.lam, grid.ll.phi),
                (reference.ll.lam, reference.ll.phi)
            );
            assert_eq!(
                (grid.ur.lam, grid.ur.phi),
                (reference.ur.lam, reference.ur.phi)
            );
            for (i, (g, r)) in grid.cvs.iter().zip(reference.cvs.iter()).enumerate() {
                assert_eq!((g.lam, g.phi), (r.lam, r.phi), "{name}: node {i}");
            }
        }
    }

    #[test]
    fn tiff_gdal_metadata_parent_grid_name() {
        let md = Metadata::parse(concat!(
            r#"<GDALMetadata>"#,
            r#"<Item name="grid_name">fqsub03s</Item>"#,
            r#"<Item name="parent_grid_name">fortq30s</Item>"#,
            r#"<Item name="DESCRIPTION" sample="0" role="description">latitude_offset</Item>"#,
            r#"<Item name="DESCRIPTION" sample="1" role="description">longitude_offset</Item>"#,
            r#"</GDALMetadata>"#,
        ))
        .expect("Failed to parse GDAL metadata");

        assert_eq!(md.grid_name, Some(GridId::from("fqsub03s".as_bytes())));
        assert_eq!(
            md.parent_grid_name,
            Some(GridId::from("fortq30s".as_bytes()))
        );
    }

    #[test]
    fn tiff_100800401() {
        setup();

        let catalog = Catalog::default();
        load_tiff!(&catalog, "es_cat_icgc_100800401.tif");

        let grids = catalog
            .find("es_cat_icgc_100800401.tif")
            .unwrap()
            .collect::<Vec<_>>();
        assert_eq!(grids.len(), 1);

        let grid = grids[0];
        assert!(grid.is_root());
        //assert_eq!(grid.id.as_str(), "0INT2GRS");
        assert_eq!(grid.cvs.len(), 1591);
    }
}
