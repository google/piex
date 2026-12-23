use piex::extractor::{
    extract_arw, extract_cr2, extract_cr3, extract_dng, extract_nef, extract_orf, extract_pef,
    extract_raf, extract_rw2, extract_srw, get_dng_information, get_olympus_preview_image,
    get_orientation, get_preview_image_data_into, raf_get_dimension, raf_get_orientation,
};
use piex::stream::{ByteSliceStream, Endian, StreamInterface};
use piex::tiff::tags::olympus::{
    OLYMPUS_TAG_ASPECT_FRAME, OLYMPUS_TAG_CAMERA_SETTINGS, OLYMPUS_TAG_RAW_PROCESSING,
};
use piex::tiff::tags::panasonic::*;
use piex::tiff::tags::pentax::*;
use piex::tiff::tags::tiff::*;
use piex::tiff::TiffType;
use piex::types::{ColorSpace, PiexError, PreviewImageData};

struct TestTiffBuilder {
    buf: Vec<u8>,
    endian: Endian,
}

impl TestTiffBuilder {
    fn new(endian: Endian) -> Self {
        Self { buf: Vec::new(), endian }
    }

    fn write_header(&mut self, first_ifd_offset: u32) {
        match self.endian {
            Endian::Little => {
                self.buf.extend_from_slice(b"II");
                self.buf.extend_from_slice(&42u16.to_le_bytes());
                self.buf.extend_from_slice(&first_ifd_offset.to_le_bytes());
            }
            Endian::Big => {
                self.buf.extend_from_slice(b"MM");
                self.buf.extend_from_slice(&42u16.to_be_bytes());
                self.buf.extend_from_slice(&first_ifd_offset.to_be_bytes());
            }
        }
    }

    fn pack_u16(&self, val: u16) -> [u8; 2] {
        match self.endian {
            Endian::Little => val.to_le_bytes(),
            Endian::Big => val.to_be_bytes(),
        }
    }

    fn pack_u32(&self, val: u32) -> [u8; 4] {
        match self.endian {
            Endian::Little => val.to_le_bytes(),
            Endian::Big => val.to_be_bytes(),
        }
    }

    fn write_entry_inline(&mut self, tag: u16, type_: TiffType, count: u32, inline_bytes: &[u8]) {
        self.buf.extend_from_slice(&self.pack_u16(tag));
        self.buf.extend_from_slice(&self.pack_u16(type_ as u16));
        self.buf.extend_from_slice(&self.pack_u32(count));
        let mut value_field = [0u8; 4];
        let copy_len = inline_bytes.len().min(4);
        value_field[..copy_len].copy_from_slice(&inline_bytes[..copy_len]);
        self.buf.extend_from_slice(&value_field);
    }

    fn write_entry_offset(&mut self, tag: u16, type_: TiffType, count: u32, data_offset: u32) {
        self.buf.extend_from_slice(&self.pack_u16(tag));
        self.buf.extend_from_slice(&self.pack_u16(type_ as u16));
        self.buf.extend_from_slice(&self.pack_u32(count));
        self.buf.extend_from_slice(&self.pack_u32(data_offset));
    }

    fn write_jpeg_header(&mut self, offset: usize, width: u16, height: u16) {
        if self.buf.len() < offset + 15 {
            self.buf.resize(offset + 15, 0);
        }
        self.buf[offset..offset + 2].copy_from_slice(&[0xFF, 0xD8]); // SOI
        self.buf[offset + 2..offset + 4].copy_from_slice(&[0xFF, 0xC0]); // SOF0
        self.buf[offset + 4..offset + 6].copy_from_slice(&[0x00, 0x0B]); // length = 11
        self.buf[offset + 6] = 8; // precision
        self.buf[offset + 7..offset + 9].copy_from_slice(&height.to_be_bytes()); // height
        self.buf[offset + 9..offset + 11].copy_from_slice(&width.to_be_bytes()); // width
        self.buf[offset + 11] = 3; // components
    }
}

#[test]
fn test_extract_arw_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8 with 3 entries
    builder.buf.extend_from_slice(&builder.pack_u16(3));
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(200),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(500),
    );
    builder.write_entry_inline(EXIF_TAG_WIDTH as u16, TiffType::Long, 1, &builder.pack_u32(6000));
    builder.buf.extend_from_slice(&builder.pack_u32(0)); // next IFD offset = 0

    builder.write_jpeg_header(200, 800, 600);

    if builder.buf.len() < 700 {
        builder.buf.resize(700, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_arw(&stream, &mut preview_data);
    assert!(res.is_ok());
    assert_eq!(preview_data.preview.offset, 200);
    assert_eq!(preview_data.preview.length, 500);
    assert_eq!(preview_data.preview.width, 800);
    assert_eq!(preview_data.preview.height, 600);
}

#[test]
fn test_extract_cr2_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8: strip tags
    builder.buf.extend_from_slice(&builder.pack_u16(3));
    builder.write_entry_inline(
        TIFF_TAG_STRIP_OFFSETS as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(100),
    );
    builder.write_entry_inline(
        TIFF_TAG_STRIP_BYTE_COUNTS as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(300),
    );
    builder.write_entry_inline(
        TIFF_TAG_COMPRESSION as u16,
        TiffType::Short,
        1,
        &builder.pack_u16(6),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    builder.write_jpeg_header(100, 1024, 768);

    if builder.buf.len() < 500 {
        builder.buf.resize(500, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_cr2(&stream, &mut preview_data);
    assert!(res.is_ok());
    assert_eq!(preview_data.preview.offset, 100);
    assert_eq!(preview_data.preview.length, 300);
    assert_eq!(preview_data.preview.width, 1024);
    assert_eq!(preview_data.preview.height, 768);
}

#[test]
fn test_extract_srw_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8
    builder.buf.extend_from_slice(&builder.pack_u16(2));
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(150),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(400),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    builder.write_jpeg_header(150, 1920, 1080);

    if builder.buf.len() < 600 {
        builder.buf.resize(600, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_srw(&stream, &mut preview_data);
    assert!(res.is_ok());
    assert_eq!(preview_data.preview.offset, 150);
    assert_eq!(preview_data.preview.length, 400);
    assert_eq!(preview_data.preview.width, 1920);
    assert_eq!(preview_data.preview.height, 1080);
}

#[test]
fn test_extract_nef_valid_preview() {
    let mut builder = TestTiffBuilder::new(Endian::Big);
    builder.write_header(8);

    // IFD0 at offset 8: image width = 4000, height = 3000, jpeg offset = 100, count = 500
    builder.buf.extend_from_slice(&builder.pack_u16(4));
    builder.write_entry_inline(
        TIFF_TAG_IMAGE_WIDTH as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(4000),
    );
    builder.write_entry_inline(
        TIFF_TAG_IMAGE_LENGTH as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(3000),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(100),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(500),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    builder.write_jpeg_header(100, 3800, 2800);

    if builder.buf.len() < 700 {
        builder.buf.resize(700, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_nef(&stream, &mut preview_data);
    assert!(res.is_ok());
    // 3800 / 4000 = 0.95 > 0.9 EPSILON, so full_width and full_height update to 3800 and 2800
    assert_eq!(preview_data.full_width, 3800);
    assert_eq!(preview_data.full_height, 2800);
}

#[test]
fn test_extract_pef_with_makernote() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8 with EXIF_TAG_EXIF_IFD pointing to EXIF IFD at offset 100
    builder.buf.extend_from_slice(&builder.pack_u16(3));
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(500),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(200),
    );
    builder.write_entry_inline(EXIF_TAG_EXIF_IFD as u16, TiffType::Long, 1, &builder.pack_u32(100));
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    if builder.buf.len() < 300 {
        builder.buf.resize(300, 0);
    }

    // EXIF IFD at offset 100 with EXIF_TAG_MAKERNOTES pointing to offset 200 (type Undefined, length 100)
    let exif_ifd_bytes = {
        let mut temp = Vec::new();
        let mut b = TestTiffBuilder::new(Endian::Little);
        temp.extend_from_slice(&b.pack_u16(1));
        b.buf.clear();
        b.write_entry_offset(EXIF_TAG_MAKERNOTES as u16, TiffType::Undefined, 100, 200);
        temp.extend_from_slice(&b.buf);
        temp.extend_from_slice(&[0, 0, 0, 0]);
        temp
    };
    builder.buf[100..100 + exif_ifd_bytes.len()].copy_from_slice(&exif_ifd_bytes);

    // Makernote at offset 200: skip offset is 6 -> Makernote IFD starts at 206
    let mn_ifd_bytes = {
        let mut temp = Vec::new();
        let mut b = TestTiffBuilder::new(Endian::Little);
        temp.extend_from_slice(&b.pack_u16(1));
        b.buf.clear();
        b.write_entry_inline(PENTAX_TAG_COLOR_SPACE as u16, TiffType::Long, 1, &b.pack_u32(0)); // 0 = Srgb
        temp.extend_from_slice(&b.buf);
        temp.extend_from_slice(&[0, 0, 0, 0]);
        temp
    };

    if builder.buf.len() < 206 + mn_ifd_bytes.len() {
        builder.buf.resize(206 + mn_ifd_bytes.len(), 0);
    }
    builder.buf[206..206 + mn_ifd_bytes.len()].copy_from_slice(&mn_ifd_bytes);

    builder.write_jpeg_header(500, 1000, 800);

    if builder.buf.len() < 800 {
        builder.buf.resize(800, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_pef(&stream, &mut preview_data);
    assert!(res.is_ok());
    assert_eq!(preview_data.color_space, ColorSpace::Srgb);
}

struct FailingHeaderStream;

impl StreamInterface for FailingHeaderStream {
    fn get_data(&self, offset: usize, data: &mut [u8]) -> Result<(), PiexError> {
        Err(PiexError::StreamReadFailed { offset, expected: data.len(), available: 0 })
    }

    fn len(&self) -> usize {
        10000
    }
}

#[test]
fn test_get_preview_image_data_propagates_stream_read_error() {
    let stream = FailingHeaderStream;
    let mut preview_data = PreviewImageData::default();
    let res = get_preview_image_data_into(&stream, &mut preview_data);
    assert!(
        matches!(res, Err(PiexError::StreamReadFailed { .. })),
        "Expected StreamReadFailed, got {:?}",
        res
    );
}

#[test]
fn test_get_orientation_propagates_stream_read_error() {
    let stream = FailingHeaderStream;
    let res = get_orientation(&stream);
    assert!(
        matches!(res, Err(PiexError::StreamReadFailed { .. })),
        "Expected StreamReadFailed, got {:?}",
        res
    );
}

#[test]
fn test_extract_pef_corrupt_makernote_fails() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8 with EXIF_TAG_EXIF_IFD pointing to EXIF IFD at offset 100
    builder.buf.extend_from_slice(&builder.pack_u16(3));
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(500),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(200),
    );
    builder.write_entry_inline(EXIF_TAG_EXIF_IFD as u16, TiffType::Long, 1, &builder.pack_u32(100));
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    if builder.buf.len() < 300 {
        builder.buf.resize(300, 0);
    }

    // EXIF IFD at offset 100 with EXIF_TAG_MAKERNOTES pointing to offset 200
    let exif_ifd_bytes = {
        let mut temp = Vec::new();
        let mut b = TestTiffBuilder::new(Endian::Little);
        temp.extend_from_slice(&b.pack_u16(1));
        b.buf.clear();
        b.write_entry_offset(EXIF_TAG_MAKERNOTES as u16, TiffType::Undefined, 100, 200);
        temp.extend_from_slice(&b.buf);
        temp.extend_from_slice(&[0, 0, 0, 0]);
        temp
    };
    builder.buf[100..100 + exif_ifd_bytes.len()].copy_from_slice(&exif_ifd_bytes);

    // Corrupt Makernote at offset 200: skip offset is 6 -> Makernote IFD starts at 206
    // Write invalid entry count (0xFFFF) at offset 206
    if builder.buf.len() < 210 {
        builder.buf.resize(210, 0);
    }
    builder.buf[206..208].copy_from_slice(&0xFFFFu16.to_le_bytes());

    builder.write_jpeg_header(500, 1000, 800);

    if builder.buf.len() < 800 {
        builder.buf.resize(800, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_pef(&stream, &mut preview_data);
    assert!(
        res.is_err(),
        "extract_pef must return Err when Pentax Makernote is corrupted, but got Ok"
    );
}

#[test]
fn test_get_dng_information_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 at offset 8 with 3 entries
    let crop_offset = 200u32;
    let cfa_bytes = [2u16.to_le_bytes(), 2u16.to_le_bytes()].concat();

    builder.buf.extend_from_slice(&builder.pack_u16(3));
    builder.write_entry_offset(EXIF_TAG_DEFAULT_CROP_SIZE as u16, TiffType::Long, 2, crop_offset);
    builder.write_entry_inline(TIFF_TAG_CFA_PATTERN_DIM as u16, TiffType::Short, 2, &cfa_bytes);
    builder.write_entry_inline(
        TIFF_TAG_IMAGE_WIDTH as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(4000),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0)); // next IFD = 0

    if builder.buf.len() < 210 {
        builder.buf.resize(210, 0);
    }
    // Crop data [4000, 3000]
    builder.buf[crop_offset as usize..crop_offset as usize + 8]
        .copy_from_slice(&[4000u32.to_le_bytes(), 3000u32.to_le_bytes()].concat());

    let stream = ByteSliceStream::new(&builder.buf);
    let dng_info = get_dng_information(&stream).expect("Failed to parse DNG information");

    assert_eq!(dng_info.width, 4000);
    assert_eq!(dng_info.height, 3000);
    assert_eq!(dng_info.cfa_pattern_dim, [2, 2]);
}

#[test]
fn test_extract_dng_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    let crop_offset = 200u32;
    builder.buf.extend_from_slice(&builder.pack_u16(4));
    builder.write_entry_offset(EXIF_TAG_DEFAULT_CROP_SIZE as u16, TiffType::Long, 2, crop_offset);
    builder.write_entry_inline(
        TIFF_TAG_STRIP_OFFSETS as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(300),
    );
    builder.write_entry_inline(
        TIFF_TAG_STRIP_BYTE_COUNTS as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(1000),
    );
    builder.write_entry_inline(
        TIFF_TAG_COMPRESSION as u16,
        TiffType::Short,
        1,
        &7u16.to_le_bytes(),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    if builder.buf.len() < 1300 {
        builder.buf.resize(1300, 0);
    }
    builder.buf[crop_offset as usize..crop_offset as usize + 8]
        .copy_from_slice(&[6000u32.to_le_bytes(), 4000u32.to_le_bytes()].concat());
    builder.write_jpeg_header(300, 1920, 1080);

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();
    extract_dng(&stream, &mut preview_data).expect("extract_dng failed");

    assert_eq!(preview_data.full_width, 6000);
    assert_eq!(preview_data.full_height, 4000);
    assert_eq!(preview_data.preview.offset, 300);
    assert_eq!(preview_data.preview.length, 1000);
}

#[test]
fn test_extract_cr3_corrupt_stream() {
    let buf = vec![0u8; 100];
    let stream = ByteSliceStream::new(&buf);
    let mut preview_data = PreviewImageData::default();

    let res = extract_cr3(&stream, &mut preview_data);
    assert!(res.is_err());
}

#[test]
fn test_raf_get_orientation_and_dimension() {
    let mut buf = vec![0u8; 300];
    // Offset 84 = preview offset = 100
    buf[84..88].copy_from_slice(&100u32.to_be_bytes());
    // Offset 88 = preview length = 200
    buf[88..92].copy_from_slice(&200u32.to_be_bytes());
    // Offset 92 = CFA header offset = 50
    buf[92..96].copy_from_slice(&50u32.to_be_bytes());

    // CFA header at offset 50: 1 entry
    buf[50..54].copy_from_slice(&1u32.to_be_bytes());
    // CFA entry 0 at offset 54: id = 0x0111, length = 4, height = 3000, width = 4000
    buf[54..56].copy_from_slice(&0x0111u16.to_be_bytes());
    buf[56..58].copy_from_slice(&4u16.to_be_bytes());
    buf[58..60].copy_from_slice(&3000u16.to_be_bytes());
    buf[60..62].copy_from_slice(&4000u16.to_be_bytes());

    // Write TIFF EXIF at preview offset + 12 = 112
    let mut builder = TestTiffBuilder::new(Endian::Big);
    builder.write_header(8);
    builder.buf.extend_from_slice(&builder.pack_u16(1));
    builder.write_entry_inline(
        TIFF_TAG_ORIENTATION as u16,
        TiffType::Short,
        1,
        &builder.pack_u16(6),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    if buf.len() < 112 + builder.buf.len() {
        buf.resize(112 + builder.buf.len(), 0);
    }
    buf[112..112 + builder.buf.len()].copy_from_slice(&builder.buf);

    let stream = ByteSliceStream::new(&buf);
    let (w, h) = raf_get_dimension(&stream).expect("raf_get_dimension failed");
    assert_eq!(w, 4000);
    assert_eq!(h, 3000);

    let orient = raf_get_orientation(&stream).expect("raf_get_orientation failed");
    assert_eq!(orient, 6);

    let mut preview_data = PreviewImageData::default();
    extract_raf(&stream, &mut preview_data).expect("extract_raf failed");
    assert_eq!(preview_data.full_width, 4000);
    assert_eq!(preview_data.full_height, 3000);
    assert_eq!(preview_data.preview.offset, 100);
    assert_eq!(preview_data.preview.length, 200);
}

#[test]
fn test_extract_rw2_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    // IFD0 with border tags, ISO, and JPEG image
    builder.buf.extend_from_slice(&builder.pack_u16(6));
    builder.write_entry_inline(
        PANASONIC_TAG_LEFT_BORDER as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(0),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_TOP_BORDER as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(0),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_RIGHT_BORDER as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(4000),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_BOTTOM_BORDER as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(3000),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_ISO as u16,
        TiffType::Short,
        1,
        &builder.pack_u16(200),
    );
    builder.write_entry_offset(PANASONIC_TAG_JPEG_IMAGE as u16, TiffType::Undefined, 1000, 200);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    builder.write_jpeg_header(200, 1920, 1080);

    // EXIF header at preview_offset + 12 = 212
    let mut exif_builder = TestTiffBuilder::new(Endian::Little);
    exif_builder.write_header(8);
    exif_builder.buf.extend_from_slice(&exif_builder.pack_u16(2));
    exif_builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &exif_builder.pack_u32(500),
    );
    exif_builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &exif_builder.pack_u32(200),
    );
    exif_builder.buf.extend_from_slice(&exif_builder.pack_u32(0));

    if builder.buf.len() < 212 + exif_builder.buf.len() {
        builder.buf.resize(212 + exif_builder.buf.len(), 0);
    }
    builder.buf[212..212 + exif_builder.buf.len()].copy_from_slice(&exif_builder.buf);

    if builder.buf.len() < 1200 {
        builder.buf.resize(1200, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();
    extract_rw2(&stream, &mut preview_data).expect("extract_rw2 failed");

    assert_eq!(preview_data.full_width, 4000);
    assert_eq!(preview_data.full_height, 3000);
    assert_eq!(preview_data.iso, 200);
    assert_eq!(preview_data.preview.offset, 200);
    assert_eq!(preview_data.preview.length, 1000);
}

#[test]
fn test_get_olympus_preview_image_non_olympus() {
    let buf = vec![0u8; 100];
    let stream = ByteSliceStream::new(&buf);
    let mut preview_data = PreviewImageData::default();

    let res = get_olympus_preview_image(&stream, &mut preview_data);
    assert!(res.is_err());
}

#[test]
fn test_extract_orf_basic() {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.write_header(8);

    builder.buf.extend_from_slice(&builder.pack_u16(2));
    builder.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(200),
    );
    builder.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &builder.pack_u32(500),
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    builder.write_jpeg_header(200, 640, 480);
    if builder.buf.len() < 700 {
        builder.buf.resize(700, 0);
    }

    let stream = ByteSliceStream::new(&builder.buf);
    let mut preview_data = PreviewImageData::default();
    extract_orf(&stream, &mut preview_data).expect("extract_orf failed");

    assert_eq!(preview_data.preview.offset, 200);
    assert_eq!(preview_data.preview.length, 500);
}

fn build_orf_with_aspect_frame(aspect_frame: [u32; 4]) -> Vec<u8> {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    let write_ifd = |builder: &mut TestTiffBuilder, tag, type_, count, value: u32| {
        builder.buf.extend_from_slice(&builder.pack_u16(1));
        builder.write_entry_offset(tag as u16, type_, count, value);
        builder.buf.extend_from_slice(&builder.pack_u32(0));
    };

    builder.write_header(8);
    write_ifd(&mut builder, EXIF_TAG_EXIF_IFD, TiffType::Long, 1, 26);
    write_ifd(&mut builder, EXIF_TAG_MAKERNOTES, TiffType::Undefined, 64, 44);
    builder.buf.extend_from_slice(b"OLYMP\0\x02\0\0\0\0\0");
    // Offsets inside the MakerNote are relative to its start (44).
    write_ifd(&mut builder, OLYMPUS_TAG_RAW_PROCESSING, TiffType::Ifd, 1, 30);
    write_ifd(&mut builder, OLYMPUS_TAG_ASPECT_FRAME, TiffType::Long, 4, 48);
    for coordinate in aspect_frame {
        builder.buf.extend_from_slice(&builder.pack_u32(coordinate));
    }
    builder.buf
}

#[test]
fn test_get_olympus_preview_image_aspect_frame_overflow_ignored() {
    for (aspect_frame, expected_width, expected_height) in [
        ([0, 0, u32::MAX, 100], 123, 456),
        ([0, 0, 100, u32::MAX], 123, 456),
        ([0, 0, u32::MAX, u32::MAX], 123, 456),
        ([1, 0, u32::MAX, 100], u32::MAX, 101),
        ([0, 1, 100, u32::MAX], u32::MAX, 101),
    ] {
        let orf_bytes = build_orf_with_aspect_frame(aspect_frame);
        let mut preview_data =
            PreviewImageData { full_width: 123, full_height: 456, ..PreviewImageData::default() };
        get_olympus_preview_image(&ByteSliceStream::new(&orf_bytes), &mut preview_data)
            .unwrap_or_else(|err| {
                panic!("get_olympus_preview_image failed for {aspect_frame:?}: {err}")
            });
        assert_eq!(
            (preview_data.full_width, preview_data.full_height),
            (expected_width, expected_height),
            "aspect_frame={aspect_frame:?}",
        );
    }
}

fn build_orf_with_makernote_tag_0037(type_: TiffType, count: u32, value: u32) -> Vec<u8> {
    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.buf.extend_from_slice(b"IIRO");
    builder.buf.extend_from_slice(&builder.pack_u32(8)); // IFD0 at 8

    // IFD0 at 8 (30 bytes -> 38): Orientation = 6 and ExifIFD at 38.
    builder.buf.extend_from_slice(&builder.pack_u16(2));
    builder.write_entry_inline(
        TIFF_TAG_ORIENTATION as u16,
        TiffType::Short,
        1,
        &builder.pack_u16(6),
    );
    builder.write_entry_offset(EXIF_TAG_EXIF_IFD as u16, TiffType::Long, 1, 38);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    // ExifIFD at 38 (18 bytes -> 56): MakerNote at 56; length patched below.
    builder.buf.extend_from_slice(&builder.pack_u16(1));
    let mn_count_pos = builder.buf.len() + 4;
    builder.write_entry_offset(EXIF_TAG_MAKERNOTES as u16, TiffType::Undefined, 0, 56);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    // MakerNote starts at 56; all offsets inside are relative to 56.
    let mn_start = builder.buf.len();
    assert_eq!(mn_start, 56);
    builder.buf.extend_from_slice(b"OLYMP\0\x02\0\0\0\0\0"); // 12-byte header

    let mn_entry_count: u16 = 4;
    let cs_ifd_rel: u32 = 12 + 2 + (mn_entry_count as u32) * 12 + 4;
    let rp_ifd_rel: u32 = cs_ifd_rel + (2 + 2 * 12 + 4);
    let aspect_rel: u32 = rp_ifd_rel + (2 + 12 + 4);
    let thumb_rel: u32 = aspect_rel + 16;
    let extra_rel: u32 = thumb_rel + 8;
    assert_eq!(extra_rel, 138);

    // MakerNote IFD at 68 (relative 12).
    builder.buf.extend_from_slice(&builder.pack_u16(mn_entry_count));
    builder.write_entry_offset(PENTAX_TAG_COLOR_SPACE as u16, type_, count, value);
    builder.write_entry_offset(0x0100, TiffType::Undefined, 8, thumb_rel);
    builder.write_entry_offset(OLYMPUS_TAG_CAMERA_SETTINGS as u16, TiffType::Ifd, 1, cs_ifd_rel);
    builder.write_entry_offset(OLYMPUS_TAG_RAW_PROCESSING as u16, TiffType::Ifd, 1, rp_ifd_rel);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    // CameraSettings IFD at 56 + cs_ifd_rel.
    assert_eq!(builder.buf.len() - mn_start, cs_ifd_rel as usize);
    builder.buf.extend_from_slice(&builder.pack_u16(2));
    builder.write_entry_offset(0x0101, TiffType::Long, 1, 200);
    builder.write_entry_offset(0x0102, TiffType::Long, 1, 500);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    // RawProcessing IFD at 56 + rp_ifd_rel.
    assert_eq!(builder.buf.len() - mn_start, rp_ifd_rel as usize);
    builder.buf.extend_from_slice(&builder.pack_u16(1));
    builder.write_entry_offset(OLYMPUS_TAG_ASPECT_FRAME as u16, TiffType::Long, 4, aspect_rel);
    builder.buf.extend_from_slice(&builder.pack_u32(0));

    // AspectFrame payload [0, 0, 3999, 2999] -> 4000x3000.
    assert_eq!(builder.buf.len() - mn_start, aspect_rel as usize);
    for coord in [0u32, 0, 3999, 2999] {
        builder.buf.extend_from_slice(&builder.pack_u32(coord));
    }

    // 8-byte thumbnail payload and 8-byte valid extra payload for out-of-line 0x0037.
    assert_eq!(builder.buf.len() - mn_start, thumb_rel as usize);
    builder.buf.extend_from_slice(&[0xFF, 0xD8, 0, 0, 0, 0, 0xFF, 0xD9]);
    assert_eq!(builder.buf.len() - mn_start, extra_rel as usize);
    builder.buf.extend_from_slice(&[0u8; 8]);

    let mn_len = (builder.buf.len() - mn_start) as u32;
    let mn_len_bytes = builder.pack_u32(mn_len);
    builder.buf[mn_count_pos..mn_count_pos + 4].copy_from_slice(&mn_len_bytes);
    builder.buf
}

#[test]
fn test_get_olympus_preview_image_valid_tag_0037_succeeds() {
    // Inline SHORT (count 1) and in-bounds out-of-line LONG (count 2) tag 0x0037.
    for (type_, count, value) in [(TiffType::Short, 1, 0), (TiffType::Long, 2, 138)] {
        let orf_bytes = build_orf_with_makernote_tag_0037(type_, count, value);
        let mut preview_data = PreviewImageData::default();
        get_olympus_preview_image(&ByteSliceStream::new(&orf_bytes), &mut preview_data)
            .unwrap_or_else(|err| {
                panic!("unexpected error for (type={type_:?}, count={count}, value={value}): {err}")
            });
        assert_eq!(
            (
                preview_data.thumbnail.offset,
                preview_data.thumbnail.length,
                preview_data.preview.offset,
                preview_data.preview.length,
                preview_data.full_width,
                preview_data.full_height,
            ),
            (56 + 130, 8, 56 + 200, 500, 4000, 3000),
            "type={type_:?}, count={count}",
        );
    }
}

#[test]
fn test_get_olympus_preview_image_oob_tag_0037_fails() {
    // Tag 0x0037 with byte_count = 8 pointing past EOF must abort MakerNote parsing.
    let orf_bytes = build_orf_with_makernote_tag_0037(TiffType::Long, 2, 0x1_0000);
    let stream = ByteSliceStream::new(&orf_bytes);

    let mut direct_data = PreviewImageData::default();
    let res = get_olympus_preview_image(&stream, &mut direct_data);
    assert!(matches!(res, Err(PiexError::CorruptData(_))));
    assert_eq!(direct_data.thumbnail.offset, 0);
    assert_eq!(direct_data.thumbnail.length, 0);
    assert_eq!(direct_data.preview.offset, 0);
    assert_eq!(direct_data.preview.length, 0);
    assert_eq!(direct_data.full_width, 0);
    assert_eq!(direct_data.full_height, 0);

    // extract_orf ignores MakerNote errors and leaves EXIF-only fields intact.
    let mut orf_data = PreviewImageData::default();
    extract_orf(&stream, &mut orf_data).expect("extract_orf should return Ok");
    assert_eq!(orf_data.exif_orientation, 6);
    assert_eq!(orf_data.thumbnail.offset, 0);
    assert_eq!(orf_data.thumbnail.length, 0);
    assert_eq!(orf_data.preview.offset, 0);
    assert_eq!(orf_data.preview.length, 0);
    assert_eq!(orf_data.full_width, 0);
    assert_eq!(orf_data.full_height, 0);
}

#[test]
fn test_get_olympus_preview_image_overflow_tag_0037_fails() {
    // Tag 0x0037 with count * type_size > u32::MAX must abort MakerNote parsing.
    let orf_bytes = build_orf_with_makernote_tag_0037(TiffType::Long, 0x4000_0000, 0);
    let mut preview_data = PreviewImageData::default();
    let res = get_olympus_preview_image(&ByteSliceStream::new(&orf_bytes), &mut preview_data);
    assert!(matches!(res, Err(PiexError::CorruptData(_))));
    assert_eq!(preview_data.thumbnail.offset, 0);
    assert_eq!(preview_data.thumbnail.length, 0);
    assert_eq!(preview_data.preview.offset, 0);
    assert_eq!(preview_data.preview.length, 0);
    assert_eq!(preview_data.full_width, 0);
    assert_eq!(preview_data.full_height, 0);
}

#[test]
fn test_regression_crash_02_dng_orientation_fallback() {
    // TIFF header "II*\0" followed by trailer box signature "ftypcrx "
    let payload = b"\x9fII*\x00ftypcrx \x00\x00\x00\x00\x00\x00C\x03R\x02\x00\x00\x00\x00\x00\x04\x00\x00\x00\x03\x03";
    let stream = ByteSliceStream::new(payload);

    // Orientation lookup should fallback or extract orientation gracefully without failing due to pseudo-CR3 trailer
    let res = get_orientation(&stream);
    // Verified against C++ reference behavior: invalid byte order rejected with CorruptData
    assert!(matches!(res, Err(PiexError::CorruptData(_))));
}

fn build_raf_with_embedded_exif_jpeg(width: u16, height: u16) -> Vec<u8> {
    const PREVIEW_OFFSET: u32 = 148;
    const EXIF_OFFSET: usize = (PREVIEW_OFFSET + 12) as usize; // 160
    const PREVIEW_LENGTH: u32 = 1000;
    const CFA_OFFSET: u32 = 100;
    const REL_JPEG_OFFSET: u32 = 200;
    const JPEG_LENGTH: u32 = 12;

    let mut buf = vec![0u8; 2000];
    buf[..8].copy_from_slice(b"FUJIFILM");
    buf[84..88].copy_from_slice(&PREVIEW_OFFSET.to_be_bytes());
    buf[88..92].copy_from_slice(&PREVIEW_LENGTH.to_be_bytes());
    buf[92..96].copy_from_slice(&CFA_OFFSET.to_be_bytes());

    buf[100..104].copy_from_slice(&1u32.to_be_bytes());
    buf[104..106].copy_from_slice(&0x0111u16.to_be_bytes());
    buf[106..108].copy_from_slice(&4u16.to_be_bytes());
    buf[108..110].copy_from_slice(&3000u16.to_be_bytes());
    buf[110..112].copy_from_slice(&4000u16.to_be_bytes());

    let mut exif = TestTiffBuilder::new(Endian::Little);
    exif.write_header(8);
    exif.buf.extend_from_slice(&exif.pack_u16(2));
    exif.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &REL_JPEG_OFFSET.to_le_bytes(),
    );
    exif.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &JPEG_LENGTH.to_le_bytes(),
    );
    exif.buf.extend_from_slice(&exif.pack_u32(0));
    exif.write_jpeg_header(REL_JPEG_OFFSET as usize, width, height);

    buf[EXIF_OFFSET..EXIF_OFFSET + exif.buf.len()].copy_from_slice(&exif.buf);
    buf
}

fn build_rw2_with_embedded_exif_jpeg(width: u16, height: u16) -> Vec<u8> {
    const PREVIEW_OFFSET: u32 = 200;
    const EXIF_OFFSET: usize = (PREVIEW_OFFSET + 12) as usize; // 212
    const APP1_LENGTH: u16 = 600;
    const PREVIEW_LENGTH: u32 = 1000;
    const REL_JPEG_OFFSET: u32 = 300;
    const JPEG_LENGTH: u32 = 12;

    let mut builder = TestTiffBuilder::new(Endian::Little);
    builder.buf.extend_from_slice(b"II\x55\x00");
    builder.buf.extend_from_slice(&8u32.to_le_bytes());
    builder.buf.extend_from_slice(&builder.pack_u16(6));
    builder.write_entry_inline(
        PANASONIC_TAG_TOP_BORDER as u16,
        TiffType::Long,
        1,
        &0u32.to_le_bytes(),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_LEFT_BORDER as u16,
        TiffType::Long,
        1,
        &0u32.to_le_bytes(),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_BOTTOM_BORDER as u16,
        TiffType::Long,
        1,
        &3000u32.to_le_bytes(),
    );
    builder.write_entry_inline(
        PANASONIC_TAG_RIGHT_BORDER as u16,
        TiffType::Long,
        1,
        &4000u32.to_le_bytes(),
    );
    builder.write_entry_inline(PANASONIC_TAG_ISO as u16, TiffType::Short, 1, &200u16.to_le_bytes());
    builder.write_entry_offset(
        PANASONIC_TAG_JPEG_IMAGE as u16,
        TiffType::Undefined,
        PREVIEW_LENGTH,
        PREVIEW_OFFSET,
    );
    builder.buf.extend_from_slice(&builder.pack_u32(0));
    builder.buf.resize(2000, 0);

    // Outer preview JPEG at offset 200: SOI + APP1 (EXIF at 212) + SOF0 (1920x1080).
    let p = PREVIEW_OFFSET as usize;
    builder.buf[p..p + 2].copy_from_slice(&[0xFF, 0xD8]);
    builder.buf[p + 2..p + 4].copy_from_slice(&[0xFF, 0xE1]);
    builder.buf[p + 4..p + 6].copy_from_slice(&APP1_LENGTH.to_be_bytes());
    builder.buf[p + 6..p + 12].copy_from_slice(b"Exif\0\0");

    let mut exif = TestTiffBuilder::new(Endian::Little);
    exif.write_header(8);
    exif.buf.extend_from_slice(&exif.pack_u16(2));
    exif.write_entry_inline(
        TIFF_TAG_JPEG_OFFSET as u16,
        TiffType::Long,
        1,
        &REL_JPEG_OFFSET.to_le_bytes(),
    );
    exif.write_entry_inline(
        TIFF_TAG_JPEG_BYTE_COUNT as u16,
        TiffType::Long,
        1,
        &JPEG_LENGTH.to_le_bytes(),
    );
    exif.buf.extend_from_slice(&exif.pack_u32(0));
    exif.write_jpeg_header(REL_JPEG_OFFSET as usize, width, height);
    builder.buf[EXIF_OFFSET..EXIF_OFFSET + exif.buf.len()].copy_from_slice(&exif.buf);

    let sof = p + 4 + APP1_LENGTH as usize;
    builder.buf[sof..sof + 2].copy_from_slice(&[0xFF, 0xC0]);
    builder.buf[sof + 2..sof + 4].copy_from_slice(&11u16.to_be_bytes());
    builder.buf[sof + 4] = 8;
    builder.buf[sof + 5..sof + 7].copy_from_slice(&1080u16.to_be_bytes());
    builder.buf[sof + 7..sof + 9].copy_from_slice(&1920u16.to_be_bytes());
    builder.buf[sof + 9] = 3;
    builder.buf
}

#[test]
fn test_extract_raf_embedded_exif_jpeg_512px_threshold() {
    let thumb_buf = build_raf_with_embedded_exif_jpeg(512, 384);
    let mut thumb_data = PreviewImageData::default();
    extract_raf(&ByteSliceStream::new(&thumb_buf), &mut thumb_data).unwrap();
    assert_eq!(thumb_data.thumbnail.offset, 360);
    assert_eq!(thumb_data.thumbnail.length, 12);
    assert_eq!(thumb_data.thumbnail.width, 512);
    assert_eq!(thumb_data.thumbnail.height, 384);
    assert_eq!(thumb_data.preview.offset, 148);
    assert_eq!(thumb_data.preview.length, 1000);
    assert_eq!(thumb_data.preview.width, 0);
    assert_eq!(thumb_data.preview.height, 0);

    let large_buf = build_raf_with_embedded_exif_jpeg(640, 480);
    let mut large_data = PreviewImageData::default();
    extract_raf(&ByteSliceStream::new(&large_buf), &mut large_data).unwrap();
    assert_eq!(large_data.thumbnail.length, 0);
    assert_eq!(large_data.thumbnail.width, 0);
    assert_eq!(large_data.thumbnail.height, 0);
    assert_eq!(large_data.preview.offset, 148);
    assert_eq!(large_data.preview.length, 1000);
    assert_eq!(large_data.preview.width, 0);
    assert_eq!(large_data.preview.height, 0);
}

#[test]
fn test_extract_rw2_embedded_exif_jpeg_512px_threshold() {
    let thumb_buf = build_rw2_with_embedded_exif_jpeg(512, 384);
    let mut thumb_data = PreviewImageData::default();
    extract_rw2(&ByteSliceStream::new(&thumb_buf), &mut thumb_data).unwrap();
    assert_eq!(thumb_data.thumbnail.offset, 512);
    assert_eq!(thumb_data.thumbnail.length, 12);
    assert_eq!(thumb_data.thumbnail.width, 512);
    assert_eq!(thumb_data.thumbnail.height, 384);
    assert_eq!(thumb_data.preview.offset, 200);
    assert_eq!(thumb_data.preview.length, 1000);
    assert_eq!(thumb_data.preview.width, 1920);
    assert_eq!(thumb_data.preview.height, 1080);

    let large_buf = build_rw2_with_embedded_exif_jpeg(640, 480);
    let mut large_data = PreviewImageData::default();
    extract_rw2(&ByteSliceStream::new(&large_buf), &mut large_data).unwrap();
    assert_eq!(large_data.thumbnail.length, 0);
    assert_eq!(large_data.thumbnail.width, 0);
    assert_eq!(large_data.thumbnail.height, 0);
    assert_eq!(large_data.preview.offset, 200);
    assert_eq!(large_data.preview.length, 1000);
    assert_eq!(large_data.preview.width, 1920);
    assert_eq!(large_data.preview.height, 1080);
}
