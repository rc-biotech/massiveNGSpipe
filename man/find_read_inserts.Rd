\name{find_read_inserts}
\alias{find_read_inserts}
\title{Infer per-read biological insert boundaries}
\usage{
find_read_inserts(file, calls, layout, sample_reads = 18000L,
  reads_to_process = NULL, guarded = NULL, reference = NULL,
  reference_fasta = NULL, star = "STAR", reference_threads = 1L,
  reference_mode = c("intervals", "refine", "learn", "both"),
  reference_sample_reads = min(6000L, sample_reads),
  insert_refine_amb5 = 0.3, insert_pool = FALSE,
  insert_pool_median_drop = 1, insert_min_length = 19L)
}
\arguments{
\item{file}{Path to a single-end FASTQ or FASTQ.gz file.}
\item{calls}{Path for the per-read TSV. Must not already exist.}
\item{layout}{Path for the key-value layout TSV. Must not already exist.}
\item{sample_reads}{Number of reads used to learn the layout.}
\item{reads_to_process}{Maximum number of calls to write. Use NULL for all.}
\item{guarded}{Optional list with the guarded detector's adapter, cut5, and cut3.
Supply an empty adapter for input already stripped of adapters.}
\item{reference, reference_fasta}{Optional STAR transcript index and the exact FASTA
used to build it. These enable interval refinement using Python 3.10 or later.}
\item{star}{STAR executable for optional interval refinement.}
\item{reference_threads}{Number of STAR threads used for refinement.}

\item{reference_mode}{Defaults to \code{"intervals"}. Use \code{"refine"} for per-read reference refinement,
\code{"learn"} to calibrate flank widths and apply them without further
alignment, \code{"intervals"} to calibrate and align only candidate 5' additions
and poly(A) intervals, or \code{"both"} to also attempt junction rescue.}
\item{reference_sample_reads}{Number of input reads used for reference calibration,
at most 200,000. Use a compact CDS or transcript index with rRNA and tRNA.
The reference and FASTA must have matching identifiers.}
\item{insert_refine_amb5}{Minimum share of valid sequence-only insert calls
with an ambiguous 5' start to trigger refinement when a reference is
provided. Dimers and unresolved reads are excluded from the denominator.}
\item{insert_pool}{Enable the it11 single-library pooled fit after the
ambiguity check. Requires Python 3.10 or later. If the pooled median
rises, use reference refinement when available, otherwise keep seq-only.}
\item{insert_pool_median_drop}{Minimum decrease in median point insert width
to accept pooling. Pooling also requires the same adapter.}
\item{insert_min_length}{Minimum width for a valid call to have \code{keep = 1}.
Dimers, unresolved calls and shorter inserts have \code{keep = 0}. The poly(A)
point is the it07 estimate. Its interval remains available for refinement.}
}
\value{Invisibly, named paths for the calls and layout files.}
\description{
Learn one library layout from a prefix of a single-end FASTQ, then stream
zero-based, half-open insert coordinates to a TSV. An ambiguous poly(A)
call includes an inclusive interval of possible end coordinates. The end
field is a conservative point estimate. Reference refinement can move this
estimate within the compatible interval.
Reference refinement estimates point priors on the initial sample. In
combined mode, short terminal adapter prefixes can support a call when
reference placement and a calibrated flank width agree.
A possible variable 5' addition is reported as the inclusive interval
from start_lo to start_hi.
A coordinate of -1 marks an unresolved end. A guarded right-censored read
can report the observed raw length in end_lo. A dimer has no insert end.
Layout evidence, including proposed flank types and anchoring support, is
written to a second TSV.
}
\details{The standalone caller requires a C++17 compiler and zlib.
It can be run independently of the trimming and collapsing stages.
The layout records the chosen method and gate reason. With pooling or
reference enabled, it also records sequence-only widths and flags a
median rise under refinement without vetoing the output. Medians describe
point widths of called and ambiguous inserts before the length filter.}
