# BioBed

[![Crates.io](https://img.shields.io/crates/v/biobed)](https://crates.io/crates/biobed)
[![Docs.rs](https://img.shields.io/docsrs/biobed)](https://docs.rs/biobed)
[![License](https://img.shields.io/crates/l/biobed)](https://github.com/DorianCoding/biobed/blob/main/LICENSE)
[![Build](https://img.shields.io/github/actions/workflow/status/DorianCoding/biobed/ci.yml?branch=main)](https://github.com/DorianCoding/biobed/actions)

A Rust library for parsing, validating, editing and serializing [BED (Browser Extensible Data)](https://en.wikipedia.org/wiki/BED_(file_format)) files.

BioBed provides a typed representation of the BED format: a `BedRecord` for a single line (12 fields, the first three mandatory) and a `BedFile` for a complete file (optional `track` / `browser` / comment header plus a list of records). Coordinates follow the BED convention: 0-based, half-open.

**No function panics on invalid input**: every fallible operation returns a typed `BedError` through the `BedResult` alias.
**No dependancies**

## Features

- Create, modify and serialize BED records and files
- Full validation of the BED format:
  - `chrom_start <= chrom_end`
  - `score` between 0 and 1000
  - thick region inside `[chrom_start, chrom_end]`
  - `item_rgb` as a valid `R,G,B` triplet (0-255 per component)
  - blocks (`block_sizes` / `block_starts`) consistent and contained in the record interval
- Getters and setters for every public field
- Parsing of complete files with 1-based line numbers in error messages
- Reading from and writing to disk

## Installation

Add this to your `Cargo.toml`:

```toml
[dependencies]
biobed = "0.1"
```

Or with the cargo CLI:

```sh
cargo add biobed
```

## Usage

```rust
use biobed::*;

fn main() -> BedResult<()> {
    let mut bed = BedFile::new();
    bed.add_header_line("track name=\"demo\"");

    let mut rec = BedRecord::new("chr1", 100, 500)?;
    rec.set_name("geneA");
    rec.set_strand(Strand::Plus);
    rec.set_score(800)?;
    rec.set_thick(150, 450)?;
    rec.set_item_rgb("255,0,0")?;
    rec.set_blocks(vec![100, 100], vec![0, 200])?;
    bed.push(rec);

    // Serialize to a BED string (or write it to disk with bed.write("out.bed")?)
    let text = bed.to_string();
    println!("{text}");

    // Parse it back
    let parsed = BedFile::parse(&text)?;
    assert_eq!(parsed.get_records().get().len(), 1);
    Ok(())
}
```

Invalid input is reported as an error, never as a panic:

```rust
use biobed::*;

let mut rec = BedRecord::new("chr1", 100, 500).unwrap();
let err = rec.set_thick(150, 520).unwrap_err();
assert!(matches!(
    err.get_kind(),
    BedErrorKind::ThickRegionOutOfInterval { .. }
));
```

## Documentation

- API reference on [docs.rs](https://docs.rs/biobed)
- Crate page on [crates.io](https://crates.io/crates/biobed)
- Format specification: [BED on Wikipedia](https://en.wikipedia.org/wiki/BED_(file_format))

## License

Licensed under the MIT License. See [LICENSE](https://github.com/GZ551/biobed/blob/main/LICENSE).
Usage of LLMs to generate the crate.
