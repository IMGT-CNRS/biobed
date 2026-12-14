//! BED file parsing, validation and serialization.
//!
//! Made with Mistral AI, approved by authors.
//!
//! # Overview
//!
//! This crate provides a typed representation of the BED (Browser Extensible
//! Data) format: [`BedRecord`] for a single line (12 fields, the first three
//! being mandatory) and [`BedFile`] for a complete file (optional `track` /
//! `browser` / comment header plus a list of records).
//!
//! Coordinates follow the BED convention: 0-based, half-open, so
//! `chrom_start` is included and `chrom_end` is excluded.
//!
//! No function in this crate panics: every invalid input is reported through
//! the [`BedError`] type, and the standard [`BedResult`] alias is used as the
//! return type of all fallible operations.
//!
//! # Validation rules enforced
//!
//! - `chrom_start <= chrom_end`;
//! - `score` between 0 and 1000 (inclusive, per the BED specification);
//! - the thick region must satisfy `thick_start <= thick_end` and lie inside
//!   `[chrom_start, chrom_end]`;
//! - `item_rgb` must be a comma-separated `R,G,B` triplet with each component
//!   between 0 and 255;
//! - `block_sizes` and `block_starts` must have the same length, and every
//!   block must fit inside the record interval
//!   (`block_start[i] + block_size[i] <= chrom_end - chrom_start`).
//!
//! # Example
//!
//! ```
//! # use biobed::*;
//! let mut bed = BedFile::new();
//! bed.add_header_line("track name=\"demo\"");
//!
//! let mut rec = BedRecord::new("chr1", 100, 500)?;
//! rec.set_name("geneA");
//! rec.set_strand(Strand::Plus);
//! rec.set_score(800)?;
//! rec.set_thick(150, 450)?;
//! rec.set_item_rgb("255,0,0")?;
//! rec.set_blocks(vec![100, 100], vec![0, 200])?;
//! bed.push(rec);
//!
//! let text = bed.to_string();
//! assert!(text.contains("chr1\t100\t500\tgeneA\t800\t+\t150\t450\t255,0,0\t2\t100,100\t0,200"));
//!
//! let parsed = BedFile::parse(&text)?;
//! assert_eq!(parsed.records.0.len(), 1);
//! # Ok::<(), BedError>(())
//! ```
//!
//! # Errors
//!
//! This crate never panics on invalid input: fallible operations return a
//! [`BedError`] instead. There is therefore no `should_panic` test to write;
//! assert on the returned error instead.
//!
//! ```
//! # use biobed::*;
//! let mut rec = BedRecord::new("chr1", 100, 500).unwrap();
//! rec.set_name("geneA");
//!
//! // The thick region [150, 520] lies outside [100, 500]: an error is
//! // returned, the program does not panic.
//! let err = rec.set_thick(150, 520).unwrap_err();
//! assert!(matches!(
//!     err.get_kind(),
//!     BedErrorKind::ThickRegionOutOfInterval { .. }
//! ));
//! ```
#![warn(missing_docs)]
#![deny(unused_imports)]
#![deny(unused_crate_dependencies)]
#![deny(clippy::std_instead_of_core)]
#![deny(clippy::alloc_instead_of_core)]
use core::fmt;
use core::fmt::Display;
use core::str::FromStr;
use std::fs;
use std::io::BufRead;
use std::io::BufReader;
use std::io::Lines;
use std::path::Path;

const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Standard result type for the BED library.
pub type BedResult<T> = Result<T, BedError>;

/// Error returned by the operations of the BED library.
///
/// No function in this library panics: any invalid input is reported
/// through a `BedError` value.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// let res = BedRecord::new("chr1", 300, 200);
/// assert!(res.is_err());
/// let err = res.unwrap_err();
/// println!("{err}");
/// ```
#[derive(Debug)]
pub struct BedError {
    /// The category of the error.
    pub kind: BedErrorKind,
}

impl BedError {
    /// Returns a reference to the error category.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let err = BedRecord::new("chr1", 10, 5).unwrap_err();
    /// assert!(matches!(err.get_kind(), BedErrorKind::InvalidInterval { .. }));
    /// ```
    #[must_use]
    pub fn get_kind(&self) -> &BedErrorKind {
        &self.kind
    }

    /// Replaces the error category.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut err = BedRecord::new("chr1", 10, 5).unwrap_err();
    /// err.set_kind(BedErrorKind::ScoreOutOfRange(2000));
    /// assert!(matches!(err.get_kind(), BedErrorKind::ScoreOutOfRange(2000)));
    /// ```
    pub fn set_kind(&mut self, kind: BedErrorKind) {
        self.kind = kind;
    }

    /// Attaches a 1-based line number to a parse error.
    fn at_line(mut self, n: usize) -> Self {
        if let BedErrorKind::Parse { line, .. } = &mut self.kind {
            *line = Some(n);
        }
        self
    }
}

/// Strand of a BED record.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// # use core::str::FromStr;
/// let s = Strand::from_str("+").unwrap();
/// assert_eq!(s, Strand::Plus);
/// assert_eq!(s.to_string(), "+");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Strand {
    /// Forward strand (`+`).
    Plus,
    /// Reverse strand (`-`).
    Minus,
    /// Unknown strand (`.`).
    #[default]
    Unknown,
}

impl FromStr for Strand {
    type Err = BedError;

    /// Parses a strand from its one-character BED representation.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// # use core::str::FromStr;
    /// assert_eq!(Strand::from_str("-").unwrap(), Strand::Minus);
    /// assert!(Strand::from_str("x").is_err());
    /// assert!(Strand::from_str("++").is_err());
    /// ```
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let chars = s.to_ascii_lowercase();
        let mut chars = chars.trim().chars();
        match (chars.next(), chars.next()) {
            (_, Some(_)) | (None, _) => Err(BedError {
                kind: BedErrorKind::Parse {
                    line: None,
                    message: format!("Strand {} has invalid type.", s),
                },
            }),
            (Some(b), None) => match b {
                '+' => Ok(Strand::Plus),
                '-' => Ok(Strand::Minus),
                '.' => Ok(Strand::Unknown),
                _ => Err(BedError {
                    kind: BedErrorKind::Parse {
                        line: None,
                        message: format!("Strand {} has invalid type.", s),
                    },
                }),
            },
        }
    }
}

impl Display for Strand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}",
            match self {
                Strand::Plus => "+",
                Strand::Minus => "-",
                Strand::Unknown => ".",
            }
        )
    }
}

/// List of BED records.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// let mut records = BedRecords::default();
/// records.set(vec![BedRecord::new("chr1", 0, 100).unwrap()]);
/// assert_eq!(records.get().len(), 1);
/// ```
#[derive(Debug, Clone, Default)]
pub struct BedRecords(
    /// The underlying list of records.
    pub Vec<BedRecord>,
);
impl IntoIterator for BedRecords {
    type IntoIter = std::vec::IntoIter<Self::Item>;
    type Item = BedRecord;
    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}
impl BedRecords {
    /// Returns a reference to the underlying list of records.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let records = BedRecords::default();
    /// assert!(records.get().is_empty());
    /// ```
    #[must_use]
    pub fn get(&self) -> &Vec<BedRecord> {
        &self.0
    }

    /// Replaces the underlying list of records.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut records = BedRecords::default();
    /// records.set(vec![BedRecord::new("chr1", 0, 100).unwrap()]);
    /// assert_eq!(records.get().len(), 1);
    /// ```
    pub fn set(&mut self, records: Vec<BedRecord>) {
        self.0 = records;
    }
}

/// The category of a [`BedError`].
#[derive(Debug)]
pub enum BedErrorKind {
    /// `chrom_start` is greater than `chrom_end`.
    InvalidInterval {
        /// Start position.
        start: u64,
        /// End position.
        end: u64,
    },
    /// Score outside the allowed range (0 to 1000 inclusive).
    ScoreOutOfRange(u32),
    /// The thick region is inconsistent (start greater than end).
    InvalidThickRegion {
        /// Start position.
        start: u64,
        /// End position.
        end: u64,
    },
    /// The thick region lies outside `[chrom_start, chrom_end]`.
    ThickRegionOutOfInterval {
        /// Thick region start.
        thick_start: u64,
        /// Thick region end.
        thick_end: u64,
        /// Record start.
        chrom_start: u64,
        /// Record end.
        chrom_end: u64,
    },
    /// The RGB color is not a valid `R,G,B` triplet with components in 0-255.
    InvalidRgb(String),
    /// `block_sizes` and `block_starts` have different lengths.
    BlockLengthMismatch {
        /// Number of block sizes.
        sizes: usize,
        /// Number of block starts.
        starts: usize,
    },
    /// A block extends beyond the end of the record interval.
    BlockOutOfBounds {
        /// Index of the offending block.
        index: usize,
        /// Start of the offending block (relative to `chrom_start`).
        block_start: u64,
        /// Size of the offending block.
        block_size: u64,
        /// Length of the record interval.
        interval_length: u64,
    },
    /// Malformed BED line. `line` is `Some(n)` when the error comes from
    /// a complete file (1-based line number).
    Parse {
        /// 1-based line number, if known.
        line: Option<usize>,
        /// Human-readable description of the problem.
        message: String,
    },
    /// Input/output error while reading or writing a file.
    Io(std::io::Error),
}

impl Display for BedRecords {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut data = String::new();
        for r in self.0.iter() {
            let end = if Some(r) == self.0.last() { "" } else { "\n" };
            data.push_str(format!("{}{}", r, end).as_str());
        }
        write!(f, "{}", data)
    }
}

impl fmt::Display for BedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.kind {
            BedErrorKind::InvalidInterval { start, end } => write!(
                f,
                "invalid interval: start ({start}) is greater than end ({end})"
            ),
            BedErrorKind::ScoreOutOfRange(s) => {
                write!(f, "score out of range: {s} (expected between 0 and 1000)")
            }
            BedErrorKind::InvalidThickRegion { start, end } => write!(
                f,
                "invalid thick region: start ({start}) is greater than end ({end})"
            ),
            BedErrorKind::ThickRegionOutOfInterval {
                thick_start,
                thick_end,
                chrom_start,
                chrom_end,
            } => write!(
                f,
                "thick region [{thick_start}, {thick_end}] lies outside interval [{chrom_start}, {chrom_end}]"
            ),
            BedErrorKind::InvalidRgb(rgb) => write!(
                f,
                "invalid RGB color '{rgb}': expected 'R,G,B' with each component between 0 and 255"
            ),
            BedErrorKind::BlockLengthMismatch { sizes, starts } => write!(
                f,
                "inconsistent blocks: {sizes} size(s) for {starts} start position(s)"
            ),
            BedErrorKind::BlockOutOfBounds {
                index,
                block_start,
                block_size,
                interval_length,
            } => write!(
                f,
                "block {index} (start {block_start}, size {block_size}) exceeds the interval length {interval_length}"
            ),
            BedErrorKind::Parse { line, message } => match line {
                Some(n) => write!(f, "line {n}: {message}"),
                None => write!(f, "{message}"),
            },
            BedErrorKind::Io(e) => write!(f, "I/O error: {e}"),
        }
    }
}

impl core::error::Error for BedError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match &self.kind {
            BedErrorKind::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for BedError {
    fn from(e: std::io::Error) -> Self {
        BedError {
            kind: BedErrorKind::Io(e),
        }
    }
}

/// Represents a single record (line) of a BED file.
///
/// Coordinates are 0-based, half-open (standard BED convention):
/// the `chrom_start` base is included, the `chrom_end` base is excluded. Some fields are private to ensure correct values.
///
/// Optional fields: beyond the 3 mandatory fields, a BED record may
/// contain up to 9 additional fields.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// let mut rec = BedRecord::new("chr1", 100, 250).unwrap();
/// rec.set_name("geneA");
/// rec.set_strand(Strand::Plus);
/// rec.set_score(800).unwrap();
/// assert_eq!(rec.to_bed_line(), "chr1\t100\t250\tgeneA\t800\t+");
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedRecord {
    /// Field 1 (mandatory): chromosome or contig name.
    pub chrom: String,
    /// Field 2 (mandatory): start position (0-based, included).
    chrom_start: u64,
    /// Field 3 (mandatory): end position (0-based, excluded).
    chrom_end: u64,
    /// Field 4: record name ("." if absent).
    pub name: String,
    /// Field 5: score between 0 and 1000 (`None` if absent).
    score: Option<u16>,
    /// Field 6: strand (`+`, `-` or `.`).
    pub strand: Strand,
    /// Field 7: start of the thick region (`None` if absent).
    thick_start: Option<u64>,
    /// Field 8: end of the thick region (`None` if absent).
    thick_end: Option<u64>,
    /// Field 9: RGB color, e.g. "255,0,0" (`None` if absent).
    item_rgb: Option<String>,
    /// Field 10: number of blocks (exons).
    block_count: Option<u32>,
    /// Field 11: comma-separated block sizes.
    block_sizes: Option<Vec<u64>>,
    /// Field 12: block start positions relative to `chrom_start`.
    block_starts: Option<Vec<u64>>,
}

impl BedRecord {
    /// Creates a new BED record with the three mandatory fields.
    ///
    /// Returns `BedErrorKind::InvalidInterval` if `chrom_start > chrom_end`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 100, 200).unwrap();
    /// assert_eq!(rec.length(), 100);
    /// assert!(BedRecord::new("chr1", 300, 200).is_err());
    /// ```
    pub fn new(chrom: impl Into<String>, chrom_start: u64, chrom_end: u64) -> BedResult<Self> {
        ensure_interval(chrom_start, chrom_end)?;
        Ok(BedRecord {
            chrom: chrom.into(),
            chrom_start,
            chrom_end,
            name: ".".to_string(),
            score: None,
            strand: Strand::Unknown,
            thick_start: None,
            thick_end: None,
            item_rgb: None,
            block_count: None,
            block_sizes: None,
            block_starts: None,
        })
    }

    /// Returns the chromosome name (field 1).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// assert_eq!(rec.get_chrom(), "chr1");
    /// ```
    #[must_use]
    pub fn get_chrom(&self) -> &str {
        &self.chrom
    }

    /// Sets the chromosome name (field 1).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_chrom("chr2");
    /// assert_eq!(rec.get_chrom(), "chr2");
    /// ```
    pub fn set_chrom(&mut self, chrom: impl Into<String>) {
        self.chrom = chrom.into();
    }

    /// Returns the start position (field 2).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 100, 200).unwrap();
    /// assert_eq!(rec.get_chrom_start(), 100);
    /// ```
    #[must_use]
    pub fn get_chrom_start(&self) -> u64 {
        self.chrom_start
    }

    /// Sets the start position (field 2). Returns `BedErrorKind::InvalidInterval`
    /// if the new value exceeds `chrom_end`, or if the thick region or the
    /// blocks no longer fit inside the resulting interval.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 100, 200).unwrap();
    /// rec.set_chrom_start(50).unwrap();
    /// assert_eq!(rec.get_chrom_start(), 50);
    /// assert!(rec.set_chrom_start(500).is_err());
    /// ```
    pub fn set_chrom_start(&mut self, chrom_start: u64) -> BedResult<()> {
        ensure_interval(chrom_start, self.chrom_end)?;
        self.ensure_thick_fits(chrom_start, self.chrom_end)?;
        self.ensure_blocks_fit(
            self.block_sizes.as_deref(),
            self.block_starts.as_deref(),
            self.chrom_end - chrom_start,
        )?;
        self.chrom_start = chrom_start;
        Ok(())
    }

    /// Returns the end position (field 3).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 100, 200).unwrap();
    /// assert_eq!(rec.get_chrom_end(), 200);
    /// ```
    #[must_use]
    pub fn get_chrom_end(&self) -> u64 {
        self.chrom_end
    }

    /// Sets the end position (field 3). Returns `BedErrorKind::InvalidInterval`
    /// if the new value is lower than `chrom_start`, or if the thick region or
    /// the blocks no longer fit inside the resulting interval.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 100, 200).unwrap();
    /// rec.set_chrom_end(300).unwrap();
    /// assert_eq!(rec.get_chrom_end(), 300);
    /// assert!(rec.set_chrom_end(50).is_err());
    /// ```
    pub fn set_chrom_end(&mut self, chrom_end: u64) -> BedResult<()> {
        ensure_interval(self.chrom_start, chrom_end)?;
        self.ensure_thick_fits(self.chrom_start, chrom_end)?;
        self.ensure_blocks_fit(
            self.block_sizes.as_deref(),
            self.block_starts.as_deref(),
            chrom_end - self.chrom_start,
        )?;
        self.chrom_end = chrom_end;
        Ok(())
    }

    /// Returns the record name (field 4).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// assert_eq!(rec.get_name(), ".");
    /// ```
    #[must_use]
    pub fn get_name(&self) -> &str {
        &self.name
    }

    /// Sets the record name (field 4).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_name("geneA");
    /// assert_eq!(rec.get_name(), "geneA");
    /// ```
    pub fn set_name(&mut self, name: impl Into<String>) {
        self.name = name.into();
    }

    /// Returns the score (field 5).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// assert_eq!(rec.get_score(), None);
    /// rec.set_score(900).unwrap();
    /// assert_eq!(rec.get_score(), Some(900));
    /// ```
    #[must_use]
    pub fn get_score(&self) -> Option<u16> {
        self.score
    }

    /// Sets the score (field 5). Returns `BedErrorKind::ScoreOutOfRange`
    /// if the score exceeds 1000.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_score(1000).unwrap();
    /// assert_eq!(rec.get_score(), Some(1000));
    /// assert!(rec.set_score(1001).is_err());
    /// ```
    pub fn set_score(&mut self, score: u16) -> BedResult<()> {
        if score > 1000 {
            return Err(BedError {
                kind: BedErrorKind::ScoreOutOfRange(score as u32),
            });
        }
        self.score = Some(score);
        Ok(())
    }

    /// Returns the strand (field 6).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// assert_eq!(rec.get_strand(), Strand::Unknown);
    /// ```
    #[must_use]
    pub fn get_strand(&self) -> Strand {
        self.strand
    }

    /// Sets the strand (field 6).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_strand(Strand::Minus);
    /// assert_eq!(rec.get_strand(), Strand::Minus);
    /// ```
    pub fn set_strand(&mut self, strand: Strand) {
        self.strand = strand;
    }

    /// Returns the start of the thick region (field 7).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
    /// assert_eq!(rec.get_thick_start(), None);
    /// rec.set_thick(10, 90).unwrap();
    /// assert_eq!(rec.get_thick_start(), Some(10));
    /// ```
    #[must_use]
    pub fn get_thick_start(&self) -> Option<u64> {
        self.thick_start
    }

    /// Sets the start of the thick region (field 7). The value must lie
    /// inside `[chrom_start, chrom_end]` and not exceed `thick_end` when set.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
    /// rec.set_thick_start(10).unwrap();
    /// assert_eq!(rec.get_thick_start(), Some(10));
    /// assert!(rec.set_thick_start(200).is_err());
    /// ```
    pub fn set_thick_start(&mut self, thick_start: u64) -> BedResult<()> {
        if thick_start < self.chrom_start || thick_start > self.chrom_end {
            return Err(BedError {
                kind: BedErrorKind::ThickRegionOutOfInterval {
                    thick_start,
                    thick_end: self.thick_end.unwrap_or(self.chrom_end),
                    chrom_start: self.chrom_start,
                    chrom_end: self.chrom_end,
                },
            });
        }
        if let Some(te) = self.thick_end
            && thick_start > te
        {
            return Err(BedError {
                kind: BedErrorKind::InvalidThickRegion {
                    start: thick_start,
                    end: te,
                },
            });
        }
        self.thick_start = Some(thick_start);
        Ok(())
    }

    /// Returns the end of the thick region (field 8).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
    /// assert_eq!(rec.get_thick_end(), None);
    /// rec.set_thick(10, 90).unwrap();
    /// assert_eq!(rec.get_thick_end(), Some(90));
    /// ```
    #[must_use]
    pub fn get_thick_end(&self) -> Option<u64> {
        self.thick_end
    }

    /// Sets the end of the thick region (field 8). The value must lie
    /// inside `[chrom_start, chrom_end]` and not be lower than `thick_start`
    /// when set.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
    /// rec.set_thick_end(90).unwrap();
    /// assert_eq!(rec.get_thick_end(), Some(90));
    /// assert!(rec.set_thick_end(200).is_err());
    /// ```
    pub fn set_thick_end(&mut self, thick_end: u64) -> BedResult<()> {
        if thick_end < self.chrom_start || thick_end > self.chrom_end {
            return Err(BedError {
                kind: BedErrorKind::ThickRegionOutOfInterval {
                    thick_start: self.thick_start.unwrap_or(self.chrom_start),
                    thick_end,
                    chrom_start: self.chrom_start,
                    chrom_end: self.chrom_end,
                },
            });
        }
        if let Some(ts) = self.thick_start
            && thick_end < ts
        {
            return Err(BedError {
                kind: BedErrorKind::InvalidThickRegion {
                    start: ts,
                    end: thick_end,
                },
            });
        }
        self.thick_end = Some(thick_end);
        Ok(())
    }

    /// Sets the thick region (fields 7 and 8). Returns
    /// `BedErrorKind::InvalidThickRegion` if `start > end`, or
    /// `BedErrorKind::ThickRegionOutOfInterval` if the region lies outside
    /// `[chrom_start, chrom_end]`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
    /// rec.set_thick(10, 90).unwrap();
    /// assert_eq!(rec.get_thick_start(), Some(10));
    /// assert_eq!(rec.get_thick_end(), Some(90));
    /// assert!(rec.set_thick(90, 10).is_err());
    /// assert!(rec.set_thick(0, 200).is_err());
    /// ```
    pub fn set_thick(&mut self, start: u64, end: u64) -> BedResult<()> {
        if start > end {
            return Err(BedError {
                kind: BedErrorKind::InvalidThickRegion { start, end },
            });
        }
        if start < self.chrom_start || end > self.chrom_end {
            return Err(BedError {
                kind: BedErrorKind::ThickRegionOutOfInterval {
                    thick_start: start,
                    thick_end: end,
                    chrom_start: self.chrom_start,
                    chrom_end: self.chrom_end,
                },
            });
        }
        self.thick_start = Some(start);
        self.thick_end = Some(end);
        Ok(())
    }

    /// Returns the RGB color (field 9).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// assert_eq!(rec.get_item_rgb(), None);
    /// rec.set_item_rgb("255,0,0").unwrap();
    /// assert_eq!(rec.get_item_rgb(), Some("255,0,0"));
    /// ```
    #[must_use]
    pub fn get_item_rgb(&self) -> Option<&str> {
        self.item_rgb.as_deref()
    }

    /// Sets the RGB color (field 9). The value must be a `R,G,B` triplet
    /// with each component between 0 and 255; otherwise
    /// `BedErrorKind::InvalidRgb` is returned.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_item_rgb("255,0,0").unwrap();
    /// assert!(rec.set_item_rgb("256,0,0").is_err());
    /// assert!(rec.set_item_rgb("255,0").is_err());
    /// assert!(rec.set_item_rgb("red,green,blue").is_err());
    /// ```
    pub fn set_item_rgb(&mut self, rgb: impl Into<String>) -> BedResult<()> {
        let rgb = rgb.into();
        Self::ensure_valid_rgb(&rgb)?;
        self.item_rgb = Some(rgb);
        Ok(())
    }

    /// Returns the number of blocks (field 10).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// assert_eq!(rec.get_block_count(), None);
    /// rec.set_blocks(vec![100], vec![0]).unwrap();
    /// assert_eq!(rec.get_block_count(), Some(1));
    /// ```
    #[must_use]
    pub fn get_block_count(&self) -> Option<u32> {
        self.block_count
    }

    /// Sets the number of blocks (field 10). Returns
    /// `BedErrorKind::BlockLengthMismatch` if `block_sizes` is set and its
    /// length differs from `count`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_block_count(2).unwrap();
    /// assert_eq!(rec.get_block_count(), Some(2));
    /// ```
    pub fn set_block_count(&mut self, count: u32) -> BedResult<()> {
        if let Some(sizes) = &self.block_sizes
            && sizes.len() as u32 != count
        {
            return Err(BedError {
                kind: BedErrorKind::BlockLengthMismatch {
                    sizes: sizes.len(),
                    starts: count as usize,
                },
            });
        }
        self.block_count = Some(count);
        Ok(())
    }

    /// Returns the block sizes (field 11).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_blocks(vec![100, 200], vec![0, 200]).unwrap();
    /// assert_eq!(rec.get_block_sizes(), Some(&[100u64, 200][..]));
    /// ```
    #[must_use]
    pub fn get_block_sizes(&self) -> Option<&[u64]> {
        self.block_sizes.as_deref()
    }

    /// Sets the block sizes (field 11) and updates `block_count` accordingly.
    /// Every size must fit inside the record interval, and if `block_starts`
    /// is set, the lengths must match and each block must fit.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_block_sizes(vec![100, 200]).unwrap();
    /// assert_eq!(rec.get_block_count(), Some(2));
    /// assert!(rec.set_block_sizes(vec![600]).is_err());
    /// ```
    pub fn set_block_sizes(&mut self, sizes: Vec<u64>) -> BedResult<()> {
        let length = self.length();
        if let Some(starts) = self.block_starts.as_deref() {
            self.ensure_blocks_fit(Some(&sizes), Some(starts), length)?;
        } else if sizes.iter().any(|&s| s > length) {
            return Err(BedError {
                kind: BedErrorKind::BlockOutOfBounds {
                    index: sizes.iter().position(|&s| s > length).unwrap_or(0),
                    block_start: 0,
                    block_size: *sizes.iter().find(|&&s| s > length).unwrap_or(&0),
                    interval_length: length,
                },
            });
        }
        self.block_count = Some(sizes.len() as u32);
        self.block_sizes = Some(sizes);
        Ok(())
    }

    /// Returns the block start positions (field 12).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_blocks(vec![100, 200], vec![0, 200]).unwrap();
    /// assert_eq!(rec.get_block_starts(), Some(&[0u64, 200][..]));
    /// ```
    #[must_use]
    pub fn get_block_starts(&self) -> Option<&[u64]> {
        self.block_starts.as_deref()
    }

    /// Sets the block start positions (field 12). If `block_sizes` is set,
    /// the lengths must match and each block must fit inside the record
    /// interval.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_block_starts(vec![0, 200]).unwrap();
    /// assert_eq!(rec.get_block_starts(), Some(&[0u64, 200][..]));
    /// ```
    pub fn set_block_starts(&mut self, starts: Vec<u64>) -> BedResult<()> {
        let length = self.length();
        if let Some(sizes) = self.block_sizes.as_deref() {
            self.ensure_blocks_fit(Some(sizes), Some(&starts), length)?;
        }
        self.block_starts = Some(starts);
        Ok(())
    }

    /// Sets the blocks (fields 10, 11 and 12). Returns
    /// `BedErrorKind::BlockLengthMismatch` if the two vectors do not have
    /// the same length, or `BedErrorKind::BlockOutOfBounds` if a block
    /// extends beyond `chrom_end`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
    /// rec.set_blocks(vec![100, 200], vec![0, 200]).unwrap();
    /// assert_eq!(rec.get_block_count(), Some(2));
    /// assert!(rec.set_blocks(vec![100], vec![0, 5]).is_err());
    /// assert!(rec.set_blocks(vec![400], vec![200]).is_err());
    /// ```
    pub fn set_blocks(&mut self, sizes: Vec<u64>, starts: Vec<u64>) -> BedResult<()> {
        self.ensure_blocks_fit(Some(&sizes), Some(&starts), self.length())?;
        self.block_count = Some(sizes.len() as u32);
        self.block_sizes = Some(sizes);
        self.block_starts = Some(starts);
        Ok(())
    }

    /// Directly changes the coordinates of the record. The thick region and
    /// the blocks must still fit inside the new interval. Returns
    /// `BedErrorKind::InvalidInterval` if `chrom_start > chrom_end`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
    /// rec.set_interval(50, 150).unwrap();
    /// assert_eq!(rec.length(), 100);
    /// assert!(rec.set_interval(200, 100).is_err());
    /// ```
    pub fn set_interval(&mut self, chrom_start: u64, chrom_end: u64) -> BedResult<()> {
        ensure_interval(chrom_start, chrom_end)?;
        self.ensure_thick_fits(chrom_start, chrom_end)?;
        self.ensure_blocks_fit(
            self.block_sizes.as_deref(),
            self.block_starts.as_deref(),
            chrom_end - chrom_start,
        )?;
        self.chrom_start = chrom_start;
        self.chrom_end = chrom_end;
        Ok(())
    }

    /// Length of the record in base pairs.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::new("chr1", 100, 250).unwrap();
    /// assert_eq!(rec.length(), 150);
    /// ```
    #[must_use]
    pub fn length(&self) -> u64 {
        self.chrom_end - self.chrom_start
    }

    /// Serializes the record as a single BED file line (without the
    /// trailing newline).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut rec = BedRecord::new("chr2", 1000, 5000).unwrap();
    /// rec.set_name("exons");
    /// rec.set_blocks(vec![500, 300], vec![0, 3700]).unwrap();
    /// assert_eq!(
    ///     rec.to_bed_line(),
    ///     "chr2\t1000\t5000\texons\t.\t.\t.\t.\t.\t2\t500,300\t0,3700"
    /// );
    /// ```
    #[must_use]
    pub fn to_bed_line(&self) -> String {
        let mut fields: Vec<String> = vec![
            self.chrom.clone(),
            self.chrom_start.to_string(),
            self.chrom_end.to_string(),
        ];

        // Fields 4 to 12 are only written if at least one of them is set,
        // in accordance with common practice.
        let has_optional = self.name != "."
            || self.score.is_some()
            || self.strand != Strand::Unknown
            || self.thick_start.is_some()
            || self.item_rgb.is_some()
            || self.block_count.is_some();

        if has_optional {
            fields.push(self.name.clone());

            let has_after_score = self.strand != Strand::Unknown
                || self.thick_start.is_some()
                || self.item_rgb.is_some()
                || self.block_count.is_some();

            if has_after_score || self.score.is_some() {
                fields.push(match self.score {
                    Some(s) => s.to_string(),
                    None => ".".to_string(),
                });

                let has_after_strand = self.thick_start.is_some()
                    || self.item_rgb.is_some()
                    || self.block_count.is_some();

                if has_after_strand || self.strand != Strand::Unknown {
                    fields.push(self.strand.to_string());

                    let has_after_thick = self.item_rgb.is_some() || self.block_count.is_some();

                    if has_after_thick || self.thick_start.is_some() {
                        fields.push(match self.thick_start {
                            Some(t) => t.to_string(),
                            None => ".".to_string(),
                        });
                        fields.push(match self.thick_end {
                            Some(t) => t.to_string(),
                            None => ".".to_string(),
                        });

                        if self.block_count.is_some() || self.item_rgb.is_some() {
                            fields.push(match &self.item_rgb {
                                Some(rgb) => rgb.clone(),
                                None => ".".to_string(),
                            });

                            if let Some(count) = self.block_count {
                                let sizes = self
                                    .block_sizes
                                    .as_ref()
                                    .map(|v| {
                                        v.iter()
                                            .map(|x| x.to_string())
                                            .collect::<Vec<_>>()
                                            .join(",")
                                    })
                                    .unwrap_or_else(|| ".".to_string());
                                let starts = self
                                    .block_starts
                                    .as_ref()
                                    .map(|v| {
                                        v.iter()
                                            .map(|x| x.to_string())
                                            .collect::<Vec<_>>()
                                            .join(",")
                                    })
                                    .unwrap_or_else(|| ".".to_string());
                                fields.push(count.to_string());
                                fields.push(sizes);
                                fields.push(starts);
                            }
                        }
                    }
                }
            }
        }

        fields.join("\t")
    }

    /// Parses a single BED file line into a record.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let rec = BedRecord::from_bed_line("chr1\t100\t200\tgeneA\t900\t+").unwrap();
    /// assert_eq!(rec.name, "geneA");
    /// assert_eq!(rec.strand, Strand::Plus);
    /// assert!(BedRecord::from_bed_line("chr1\tbad\t200").is_err());
    /// ```
    pub fn from_bed_line(line: &str) -> BedResult<Self> {
        let parse_err = |message: String| BedError {
            kind: BedErrorKind::Parse {
                line: None,
                message,
            },
        };

        let fields: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        if fields.len() < 3 {
            return Err(parse_err(format!(
                "at least 3 fields required, {} provided",
                fields.len()
            )));
        }

        let chrom = fields[0].to_string();
        let chrom_start: u64 = fields[1]
            .parse()
            .map_err(|_| parse_err(format!("invalid chrom_start: '{}'", fields[1])))?;
        let chrom_end: u64 = fields[2]
            .parse()
            .map_err(|_| parse_err(format!("invalid chrom_end: '{}'", fields[2])))?;

        let mut rec = BedRecord::new(chrom, chrom_start, chrom_end)?;

        if fields.len() > 3 {
            rec.name = fields[3].to_string();
        }
        if fields.len() > 4 && fields[4] != "." {
            let score: u32 = fields[4]
                .parse()
                .map_err(|_| parse_err(format!("invalid score: '{}'", fields[4])))?;
            rec.set_score(
                u16::try_from(score)
                    .map_err(|_| parse_err(format!("invalid score: '{}'", fields[4])))?,
            )?;
        }
        if fields.len() > 5 {
            rec.strand = Strand::from_str(fields[5])?;
        }
        if fields.len() > 7 {
            let ts = if fields[6] == "." {
                None
            } else {
                Some(
                    fields[6]
                        .parse()
                        .map_err(|_| parse_err(format!("invalid thick_start: '{}'", fields[6])))?,
                )
            };
            let te = if fields[7] == "." {
                None
            } else {
                Some(
                    fields[7]
                        .parse()
                        .map_err(|_| parse_err(format!("invalid thick_end: '{}'", fields[7])))?,
                )
            };
            match (ts, te) {
                (Some(a), Some(b)) => {
                    rec.set_thick(a, b)?;
                }
                (ts_opt, te_opt) => {
                    rec.thick_start = ts_opt;
                    rec.thick_end = te_opt;
                }
            }
        }
        if fields.len() > 8 && fields[8] != "." {
            rec.set_item_rgb(fields[8])?;
        }
        if fields.len() > 11 {
            if fields[9] != "." {
                rec.block_count = Some(
                    fields[9]
                        .parse()
                        .map_err(|_| parse_err(format!("invalid block_count: '{}'", fields[9])))?,
                );
            }
            let sizes = if fields[10] == "." {
                None
            } else {
                Some(
                    fields[10]
                        .split(',')
                        .map(|x| {
                            x.parse::<u64>()
                                .map_err(|_| parse_err(format!("invalid block_sizes: '{x}'")))
                        })
                        .collect::<BedResult<Vec<u64>>>()?,
                )
            };
            let starts = if fields[11] == "." {
                None
            } else {
                Some(
                    fields[11]
                        .split(',')
                        .map(|x| {
                            x.parse::<u64>()
                                .map_err(|_| parse_err(format!("invalid block_starts: '{x}'")))
                        })
                        .collect::<BedResult<Vec<u64>>>()?,
                )
            };
            match (sizes, starts) {
                (Some(s), Some(t)) => {
                    rec.set_blocks(s, t)?;
                }
                (sizes_opt, starts_opt) => {
                    rec.block_sizes = sizes_opt;
                    rec.block_starts = starts_opt;
                }
            }
        }

        Ok(rec)
    }

    /// Checks that the current thick region lies inside `[start, end]`.
    fn ensure_thick_fits(&self, start: u64, end: u64) -> BedResult<()> {
        if let (Some(ts), Some(te)) = (self.thick_start, self.thick_end)
            && (ts < start || te > end)
        {
            return Err(BedError {
                kind: BedErrorKind::ThickRegionOutOfInterval {
                    thick_start: ts,
                    thick_end: te,
                    chrom_start: start,
                    chrom_end: end,
                },
            });
        }
        Ok(())
    }

    /// Checks that paired block sizes/starts have equal lengths and that
    /// every block fits inside an interval of the given length.
    fn ensure_blocks_fit(
        &self,
        sizes: Option<&[u64]>,
        starts: Option<&[u64]>,
        interval_length: u64,
    ) -> BedResult<()> {
        if let (Some(s), Some(t)) = (sizes, starts) {
            if s.len() != t.len() {
                return Err(BedError {
                    kind: BedErrorKind::BlockLengthMismatch {
                        sizes: s.len(),
                        starts: t.len(),
                    },
                });
            }
            for (i, (&size, &start)) in s.iter().zip(t.iter()).enumerate() {
                if start.checked_add(size).is_none_or(|e| e > interval_length) {
                    return Err(BedError {
                        kind: BedErrorKind::BlockOutOfBounds {
                            index: i,
                            block_start: start,
                            block_size: size,
                            interval_length,
                        },
                    });
                }
            }
        }
        Ok(())
    }

    /// Checks that `rgb` is a valid `R,G,B` triplet with components in 0-255.
    fn ensure_valid_rgb(rgb: &str) -> BedResult<()> {
        let parts: Vec<&str> = rgb.split(',').collect();
        if parts.len() != 3 {
            return Err(BedError {
                kind: BedErrorKind::InvalidRgb(rgb.to_string()),
            });
        }
        for part in &parts {
            match part.trim().parse::<u32>() {
                Ok(v) if v <= 255 => {}
                _ => {
                    return Err(BedError {
                        kind: BedErrorKind::InvalidRgb(rgb.to_string()),
                    });
                }
            }
        }
        Ok(())
    }
}

impl fmt::Display for BedRecord {
    /// Formats the record as a BED file line (without the trailing newline).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_bed_line())
    }
}

/// Checks that `start <= end`.
fn ensure_interval(start: u64, end: u64) -> BedResult<()> {
    if start > end {
        return Err(BedError {
            kind: BedErrorKind::InvalidInterval { start, end },
        });
    }
    Ok(())
}

/// Represents a complete BED file: an optional header and a list of records.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// let mut bed = BedFile::new();
/// bed.add_header_line("track name=\"demo\"");
/// bed.push(BedRecord::new("chr1", 100, 200).unwrap());
/// let text = bed.to_string();
/// assert!(text.contains("track name=\"demo\""));
/// assert!(text.contains("chr1\t100\t200"));
/// ```
#[derive(Debug, Clone, Default)]
pub struct BedFile {
    /// Header lines (`track`, `browser`, comments) preceding the data.
    pub header: Vec<String>,
    /// Data records of the file.
    pub records: BedRecords,
}

impl BedFile {
    /// Creates an empty BED file.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let bed = BedFile::new();
    /// assert!(bed.get_records().get().is_empty());
    /// ```
    pub fn new() -> Self {
        BedFile::default()
    }

    /// Returns the header lines.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.add_header_line("track name=\"demo\"");
    /// assert_eq!(bed.get_header().len(), 1);
    /// ```
    #[must_use]
    pub fn get_header(&self) -> &[String] {
        &self.header
    }

    /// Replaces the header lines.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.set_header(vec!["track name=\"demo\"".to_string()]);
    /// assert_eq!(bed.get_header().len(), 1);
    /// ```
    pub fn set_header(&mut self, header: Vec<String>) {
        self.header = header;
    }

    /// Returns the records of the file.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// assert_eq!(bed.get_records().get().len(), 1);
    /// ```
    #[must_use]
    pub fn get_records(&self) -> &BedRecords {
        &self.records
    }

    /// Replaces the records of the file.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// let mut records = BedRecords::default();
    /// records.set(vec![BedRecord::new("chr1", 0, 100).unwrap()]);
    /// bed.set_records(records);
    /// assert_eq!(bed.get_records().get().len(), 1);
    /// ```
    pub fn set_records(&mut self, records: BedRecords) {
        self.records = records;
    }

    /// Adds a header line (`track`, `browser`, etc.).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.add_header_line("track name=\"demo\"");
    /// assert_eq!(bed.get_header().len(), 1);
    /// ```
    pub fn add_header_line(&mut self, line: impl Into<String>) {
        self.header.push(line.into());
    }

    /// Appends a record at the end of the file.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// assert_eq!(bed.get_records().get().len(), 1);
    /// ```
    pub fn push(&mut self, record: BedRecord) {
        self.records.0.push(record);
    }

    /// Returns a mutable reference to the record at the given index.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// if let Some(rec) = bed.get_mut(0) {
    ///     rec.set_name("geneA");
    /// }
    /// assert_eq!(bed.get_records().get()[0].name, "geneA");
    /// assert!(bed.get_mut(10).is_none());
    /// ```
    pub fn get_mut(&mut self, index: usize) -> Option<&mut BedRecord> {
        self.records.0.get_mut(index)
    }

    /// Removes and returns the record at the given index.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// let removed = bed.remove(0);
    /// assert!(removed.is_some());
    /// assert!(bed.get_records().get().is_empty());
    /// assert!(bed.remove(0).is_none());
    /// ```
    pub fn remove(&mut self, index: usize) -> Option<BedRecord> {
        if index < self.records.0.len() {
            Some(self.records.0.remove(index))
        } else {
            None
        }
    }

    /// Writes the BED file to disk.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use biobed::*;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// bed.write("output.bed").unwrap();
    /// ```
    pub fn write<P: AsRef<Path>>(&self, path: P) -> BedResult<()> {
        fs::write(path, self.to_string()).map_err(BedError::from)
    }

    /// Reads a BED file from disk.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use biobed::*;
    /// let bed = BedFile::read("input.bed").unwrap();
    /// println!("{} records", bed.get_records().get().len());
    /// ```
    pub fn read<P: AsRef<Path>>(path: P) -> BedResult<Self> {
        let content = fs::read_to_string(path).map_err(BedError::from)?;
        Self::parse(&content)
    }
    /// Writes the BED file to Writer.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use biobed::*;
    /// # use std::io::Cursor;
    /// let mut bed = BedFile::new();
    /// bed.push(BedRecord::new("chr1", 0, 100).unwrap());
    /// let mut curs = Cursor::new(Vec::new());
    /// bed.writeio(&mut curs).unwrap();
    /// ```
    pub fn writeio<I: std::io::Write>(&self, writer: &mut I) -> BedResult<()> {
        writer
            .write_all(self.to_string().as_bytes())
            .map_err(BedError::from)
    }

    /// Reads a BED file from reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use biobed::*;
    /// # use std::fs::File;
    /// let mut file = File::open("input.bed").unwrap();
    /// let bed = BedFile::readio(&mut file).unwrap();
    /// println!("{} records", bed.get_records().get().len());
    /// ```
    pub fn readio<I: std::io::Read>(reader: &mut I) -> BedResult<Self> {
        let mut content = String::new();
        reader
            .read_to_string(&mut content)
            .map_err(BedError::from)?;
        Self::parse(content.trim())
    }
    /// Parses a complete BED content (header + data). Parse errors report
    /// the relevant line number (1-based).
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let content = "track name=\"demo\"\nchr1\t100\t200\tgeneA\t900\t+\n";
    /// let bed = BedFile::parse(content).unwrap();
    /// assert_eq!(bed.get_header().len(), 1);
    /// assert_eq!(bed.get_records().get().len(), 1);
    ///
    /// let err = BedFile::parse("chr1\tbad\t200\n").unwrap_err();
    /// println!("{err}"); // mentions line 1
    /// ```
    pub fn parse(content: &str) -> BedResult<Self> {
        let mut bed = BedFile::new();
        for (i, line) in content.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            if line.starts_with("track") || line.starts_with("browser") || line.starts_with('#') {
                bed.header.push(line.to_string());
            } else {
                let rec = BedRecord::from_bed_line(line).map_err(|e| e.at_line(i + 1))?;
                bed.records.0.push(rec);
            }
        }
        Ok(bed)
    }
}
impl fmt::Display for BedFile {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut out = String::new();
        let headers = if self.header.is_empty() {
            vec![format!("# Made with BioBed v.{VERSION}")]
        } else {
            self.header.clone()
        };
        for line in headers.iter() {
            out.push_str(line);
            out.push('\n');
        }
        for rec in &self.records.0 {
            out.push_str(&rec.to_bed_line());
            out.push('\n');
        }
        write!(f, "{}", out)
    }
}

/// Iterator over the lines of a BED file.
///
/// Each call to [`Iterator::next`] reads one line. Data lines are parsed
/// into [`BedRecord`]s and accumulated into the current [`BedFile`]
/// (retrievable with [`BedIterator::get_current`]); header lines (`track`,
/// `browser`, `#`) are accumulated into the header. The iterator yields
/// `Ok(())` on success and a [`BedError`] on failure.
///
/// # Examples
///
/// ```
/// # use biobed::*;
/// let data = "track name=\"demo\"\nchr1\t100\t200\tgeneA\t900\t+\n";
/// let mut it = BedIterator::new(data.as_bytes());
/// while let Some(res) = it.next() {
///     res?;
/// }
/// let bed = it.get_current();
/// assert_eq!(bed.get_header().len(), 1);
/// assert_eq!(bed.get_records().get().len(), 1);
/// # Ok::<(), BedError>(())
/// ```
pub struct BedIterator<T: std::io::Read> {
    /// Line reader over the buffered input.
    reader: Lines<BufReader<T>>,
    /// Number of lines read so far (1-based line numbers in errors).
    lines: usize,
    /// BED file accumulated from all records read so far.
    current: BedFile,
}

impl<T> BedIterator<T>
where
    T: std::io::Read,
{
    /// Creates a new iterator reading BED data from `file`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let it = BedIterator::new(&b"chr1\t0\t100\n"[..]);
    /// assert_eq!(it.line_count(), 0);
    /// ```
    pub fn new(file: T) -> Self {
        Self {
            reader: BufReader::new(file).lines(),
            lines: 0,
            current: BedFile::default(),
        }
    }

    /// Returns the BED file containing all records read so far.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut it = BedIterator::new(&b"chr1\t0\t100\n"[..]);
    /// it.next().unwrap()?;
    /// assert_eq!(it.get_current().get_records().get().len(), 1);
    /// # Ok::<(), BedError>(())
    /// ```
    #[must_use]
    pub fn get_current(&self) -> &BedFile {
        &self.current
    }

    /// Returns the number of lines read so far.
    ///
    /// # Examples
    ///
    /// ```
    /// # use biobed::*;
    /// let mut it = BedIterator::new(&b"chr1\t0\t100\nchr1\t0\t200\n"[..]);
    /// it.next().unwrap()?;
    /// it.next().unwrap()?;
    /// assert_eq!(it.line_count(), 2);
    /// # Ok::<(), BedError>(())
    /// ```
    #[must_use]
    pub fn line_count(&self) -> usize {
        self.lines
    }
}

/// The iterator yields `Ok(())` for each line read and accumulates the
/// parsed content into the current [`BedFile`]; failures are reported as
/// [`BedError`] values carrying the 1-based line number.
impl<T> Iterator for BedIterator<T>
where
    T: std::io::Read,
{
    type Item = BedResult<()>;

    fn next(&mut self) -> Option<Self::Item> {
        self.reader.next().map(|p| {
            self.lines += 1;
            match p {
                Err(e) => Err(BedError {
                    kind: BedErrorKind::Parse {
                        line: Some(self.lines),
                        message: e.to_string(),
                    },
                }),
                Ok(a) => match BedFile::parse(&a) {
                    Ok(c) => {
                        self.current.header.extend_from_slice(c.get_header());
                        self.current.records.0.extend_from_slice(&c.get_records().0);
                        Ok(())
                    }
                    Err(e) => Err(BedError {
                        kind: BedErrorKind::Parse {
                            line: Some(self.lines),
                            message: e.to_string(),
                        },
                    }),
                },
            }
        })
    }
}
#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;

    #[test]
    fn test_new_and_modify() {
        let mut rec = BedRecord::new("chr1", 100, 200).unwrap();
        rec.set_name("geneA");
        rec.set_strand(Strand::Plus);
        rec.set_score(900).unwrap();
        assert_eq!(rec.length(), 100);
        assert_eq!(rec.to_bed_line(), "chr1\t100\t200\tgeneA\t900\t+");
    }

    #[test]
    fn test_invalid_interval_is_an_error_not_a_panic() {
        let res = BedRecord::new("chr1", 300, 200);
        assert!(matches!(
            res.unwrap_err().get_kind(),
            BedErrorKind::InvalidInterval {
                start: 300,
                end: 200
            }
        ));
    }

    #[test]
    fn test_score_range() {
        let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
        rec.set_score(0).unwrap();
        rec.set_score(1000).unwrap();
        assert!(matches!(
            rec.set_score(1001).unwrap_err().get_kind(),
            BedErrorKind::ScoreOutOfRange(1001)
        ));
    }

    #[test]
    fn test_thick_region_must_be_inside_interval() {
        let mut rec = BedRecord::new("chr1", 100, 200).unwrap();
        rec.set_thick(100, 200).unwrap();
        assert!(matches!(
            rec.set_thick(50, 150).unwrap_err().get_kind(),
            BedErrorKind::ThickRegionOutOfInterval { .. }
        ));
        assert!(matches!(
            rec.set_thick(150, 250).unwrap_err().get_kind(),
            BedErrorKind::ThickRegionOutOfInterval { .. }
        ));
        assert!(matches!(
            rec.set_thick(180, 150).unwrap_err().get_kind(),
            BedErrorKind::InvalidThickRegion { .. }
        ));
    }

    #[test]
    fn test_item_rgb_validation() {
        let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
        rec.set_item_rgb("0,0,0").unwrap();
        rec.set_item_rgb("255,128,1").unwrap();
        assert!(matches!(
            rec.set_item_rgb("256,0,0").unwrap_err().get_kind(),
            BedErrorKind::InvalidRgb(_)
        ));
        assert!(matches!(
            rec.set_item_rgb("1,2").unwrap_err().get_kind(),
            BedErrorKind::InvalidRgb(_)
        ));
        assert!(matches!(
            rec.set_item_rgb("1,2,3,4").unwrap_err().get_kind(),
            BedErrorKind::InvalidRgb(_)
        ));
        assert!(matches!(
            rec.set_item_rgb("a,b,c").unwrap_err().get_kind(),
            BedErrorKind::InvalidRgb(_)
        ));
    }

    #[test]
    fn test_blocks_must_fit_inside_interval() {
        let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
        rec.set_blocks(vec![100, 200], vec![0, 200]).unwrap();
        assert!(matches!(
            rec.set_blocks(vec![400], vec![200]).unwrap_err().get_kind(),
            BedErrorKind::BlockOutOfBounds { index: 0, .. }
        ));
        assert!(matches!(
            rec.set_blocks(vec![10], vec![0, 5]).unwrap_err().get_kind(),
            BedErrorKind::BlockLengthMismatch {
                sizes: 1,
                starts: 2
            }
        ));
    }

    #[test]
    fn test_shrinking_interval_revalidates_blocks_and_thick() {
        let mut rec = BedRecord::new("chr1", 0, 500).unwrap();
        rec.set_thick(0, 400).unwrap();
        rec.set_blocks(vec![100], vec![300]).unwrap();
        assert!(matches!(
            rec.set_interval(0, 350).unwrap_err().get_kind(),
            BedErrorKind::BlockOutOfBounds { .. } | BedErrorKind::ThickRegionOutOfInterval { .. }
        ));
        assert_eq!(rec.length(), 500);
        rec.set_interval(0, 400).unwrap();
        assert_eq!(rec.length(), 400);
        assert!(rec.set_chrom_start(450).is_err());
        assert!(rec.set_chrom_end(50).is_err());
    }

    #[test]
    fn test_getters_and_setters_roundtrip() {
        let mut rec = BedRecord::new("chr1", 10, 90).unwrap();
        rec.set_chrom("chrX");
        rec.set_name("n");
        rec.set_strand(Strand::Minus);
        rec.set_score(42).unwrap();
        rec.set_thick(10, 90).unwrap();
        rec.set_item_rgb("1,2,3").unwrap();
        rec.set_blocks(vec![10], vec![0]).unwrap();
        assert_eq!(rec.get_chrom(), "chrX");
        assert_eq!(rec.get_chrom_start(), 10);
        assert_eq!(rec.get_chrom_end(), 90);
        assert_eq!(rec.get_name(), "n");
        assert_eq!(rec.get_score(), Some(42));
        assert_eq!(rec.get_strand(), Strand::Minus);
        assert_eq!(rec.get_thick_start(), Some(10));
        assert_eq!(rec.get_thick_end(), Some(90));
        assert_eq!(rec.get_item_rgb(), Some("1,2,3"));
        assert_eq!(rec.get_block_count(), Some(1));
        assert_eq!(rec.get_block_sizes(), Some(&[10u64][..]));
        assert_eq!(rec.get_block_starts(), Some(&[0u64][..]));
    }

    #[test]
    fn test_full_record_with_blocks() {
        let mut rec = BedRecord::new("chr2", 1000, 5000).unwrap();
        rec.set_name("exons");
        rec.set_blocks(vec![500, 300], vec![0, 3700]).unwrap();
        assert_eq!(
            rec.to_bed_line(),
            "chr2\t1000\t5000\texons\t.\t.\t.\t.\t.\t2\t500,300\t0,3700"
        );
    }

    #[test]
    fn test_block_length_mismatch_is_an_error() {
        let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
        assert!(matches!(
            rec.set_blocks(vec![10], vec![0, 5]).unwrap_err().get_kind(),
            BedErrorKind::BlockLengthMismatch {
                sizes: 1,
                starts: 2
            }
        ));
    }

    #[test]
    fn test_bed_file_roundtrip() {
        let mut bed = BedFile::new();
        bed.add_header_line("track name=\"test\"");
        let rec = BedRecord::new("chr1", 10, 20).unwrap();
        bed.push(rec);
        bed.get_mut(0).unwrap().set_name("a");
        let s = bed.to_string();
        let parsed = BedFile::parse(&s).unwrap();
        assert_eq!(parsed.get_header().len(), 1);
        assert_eq!(parsed.get_records().get().len(), 1);
        assert_eq!(parsed.get_records().get()[0].name, "a");
    }

    #[test]
    fn test_parse_error_reports_line_number() {
        let content = "chr1\t100\t200\nchr1\tbad\t300\n";
        let err = BedFile::parse(content).unwrap_err();
        assert!(matches!(
            err.get_kind(),
            BedErrorKind::Parse { line: Some(2), .. }
        ));
    }

    #[test]
    fn test_parse_rejects_invalid_rgb_and_out_of_bounds_blocks() {
        let bad_rgb = "chr1\t0\t100\tn\t.\t.\t.\t.\t300,0,0\n";
        assert!(matches!(
            BedFile::parse(bad_rgb).unwrap_err().get_kind(),
            BedErrorKind::InvalidRgb(_)
        ));
        // 12 fields: block_count=1, block_sizes=200, block_starts=0,
        // but the interval length is only 100, so the block is out of bounds.
        let bad_block = "chr1\t0\t100\tn\t.\t.\t.\t.\t.\t1\t200\t0\n";
        assert!(matches!(
            BedFile::parse(bad_block).unwrap_err().get_kind(),
            BedErrorKind::BlockOutOfBounds { .. }
        ));
    }

    #[test]
    fn test_bed_error_get_set_kind() {
        let mut err = BedRecord::new("chr1", 10, 5).unwrap_err();
        err.set_kind(BedErrorKind::ScoreOutOfRange(5000));
        assert!(matches!(
            err.get_kind(),
            BedErrorKind::ScoreOutOfRange(5000)
        ));
    }

    #[test]
    fn test_bed_records_get_set() {
        let mut records = BedRecords::default();
        records.set(vec![BedRecord::new("chr1", 0, 10).unwrap()]);
        assert_eq!(records.get().len(), 1);
    }
}
