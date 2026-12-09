//! dada2-rs: a Rust port of the DADA2 amplicon denoising algorithm.
//!
//! This library crate hosts the full module tree; the `dada2-rs` binary
//! (`src/main.rs`, handlers in `src/commands/`) is a thin CLI front-end over
//! these modules.
#![allow(clippy::doc_overindented_list_items)]

pub mod chimera;
pub mod chimera_diagnostics;
pub mod cli;
pub mod cluster;
pub mod cluster_trace;
pub mod collapse_no_mismatch;
pub mod containers;
pub mod dada;
pub mod derep;
pub mod error;
pub mod error_models;
pub mod evaluate;
pub mod failed_uniques;
pub mod filter;
pub mod filter_trim;
pub mod gates;
pub mod indel_events;
pub mod indel_model;
pub mod kdist_calibrate;
pub mod kmers;
pub mod learn_errors;
pub mod loess;
pub mod member_order;
pub mod merge_pairs;
pub mod metrics;
pub mod minimizers;
pub mod misc;
pub mod nwalign;
pub mod nwalign_batch;
pub mod primer_match;
pub mod primer_summary;
pub mod progress;
pub mod pval;
pub mod reference_eval;
pub mod remove_bimera;
pub mod remove_primers;
pub mod seqtab_merge;
pub mod sequence_table;
pub mod simd;
pub mod single_pass;
pub mod summary;
pub mod taxonomy;
pub mod wfa;

#[cfg(test)]
mod build_meta;
