#' @rdname find_events
#' @name find_events
#'
#' @title Find splice events from annotated exons
#'
#' @description Functions to find different types of alternative splicing
#' events from preprocessed GRanges exon data. Events include skipped exon (se),
#' included exon (ie), consecutive skipped exons (cse), consecutive included
#' exons (cie), mutatualy exclusive exons (mxe), retained intron (ri),
#' spliced intron (si), alternative 5' and 3' splice sites (a5ss / a3ss), and
#' alternative transcription start and end sites (atss / ates).
#'
#' `find_ie()`, `find_cie()` and `find_si()` are the reverse of
#' `find_se()`, `find_cse()` and `find_ri()`: the same comparison with the
#' up and down transcripts swapped. A spliced intron is an intron of an up
#' transcript that a down transcript retains, i.e. an intron that the up
#' transcript splices out.
#'
#' `find_se()` reports an exon skipped on its own: both of its neighbours
#' are kept by the partner transcript. Two or more consecutive exons skipped
#' together are reported by `find_cse()` instead, one row per exon, when
#' the exons on either side of the run match rank-adjacent exons of the
#' partner and no exon of the run overlaps the partner. The exons of one
#' run are the consecutive `exon_rank` values within a `tx_id` /
#' `event_tx_id` pair. A run that reaches the first or last exon is not a
#' cse; `find_atss()` / `find_ates()` cover it.
#'
#' `find_a5ss()` / `find_a3ss()` do not require either boundary of an exon
#' to be shared with its partner, so an exon that moved both boundaries is
#' reported as an a5ss *and* an a3ss. A first exon has no acceptor and a
#' last exon has no donor, so those boundaries never produce an a3ss /
#' a5ss, whether the first or last exon belongs to the up or to the down
#' transcript of the pair; `find_atss()` / `find_ates()` report them
#' instead by comparing where each transcript begins and ends. The other
#' boundary of a first or last exon is a real splice site and is still
#' compared. `exon_rank` runs in transcription order, so this holds on
#' both strands.
#'
#' When an exon overlaps two or more exons of its partner (a retained or
#' spliced intron), the boundaries facing the intron are left to
#' `find_ri()` / `find_si()`; only the outer boundaries of the group are
#' compared. An exon that retains an intron *and* uses a different outer
#' splice site is therefore reported as both an ri (or si) and an a5ss /
#' a3ss.
#'
#' @param gr A GRanges object with exon annotations, including 'tx_id', 'exon',
#' and 'coef_col' metadata columns and preprocessed with preprocess().
#'
#' @return A GRanges object with the detected exon ranges and the following
#' additional metadata columns:
#' \describe{
#'   \item{\code{event_type}}{The type of splicing event detected (e.g.
#'     \code{"se"}, \code{"ie"}, \code{"cse"}, \code{"cie"},
#'     \code{"mxe"}, \code{"ri"}, \code{"si"},
#'     \code{"a5ss"}, \code{"a3ss"}, \code{"atss"}, \code{"ates"}).}
#'   \item{\code{event_tx_id}}{Transcript ID of the paired transcript
#'     involved in the event.}
#'   \item{\code{event_estimate}}{DTU coefficient of the paired transcript.}
#'   \item{\code{event_<col>}}{One column per name in
#'     \code{metadata(gr)$additional_columns}, prefixed with \code{event_},
#'     carrying the corresponding value from the paired transcript.}
#' }

NULL

# for find_se
utils::globalVariables(c(
  "cand_idx", "l", "r", "l_idx", "r_idx", "pos_idx", "event_type",
  "event_tx_id"
))

#' @rdname find_events
#' @param type How an exon flanking a candidate is matched to an exon of
#' the partner transcript. One of:
#' \describe{
#'   \item{\code{"over"}}{(default) any overlap, with no coordinate in
#'     common required. The most permissive setting.}
#'   \item{\code{"boundary"}}{the two exons overlap *and* share the inner
#'     boundary of the flank, the splice site facing the candidate: the
#'     donor of the upstream flank and the acceptor of the downstream one.
#'     On \code{"+"} that is the end of the left exon and the start of the
#'     right one; on \code{"-"} the reverse. The outer boundaries may
#'     differ.}
#'   \item{\code{"identical"}}{the two exons are identical (same start and
#'     same end). The strictest setting.}
#' }
#' @param inverse If TRUE, swaps the up and down transcripts: `find_se()`
#' then identifies included exons instead of skipped exons, `find_cse()`
#' consecutive included exons, and `find_ri()` spliced introns instead of
#' retained introns.
#' @param ... Further arguments passed to [GenomicRanges::findOverlaps()]
#' when matching flanking exons, e.g. `minoverlap = 5L` to require at least
#' 5 bp of overlap. Do not pass `select`, which changes the return type.
#' `maxgap` can also be used, to let `"over"` and `"boundary"` match exons
#' that do not overlap at all.
#' @return `find_se()`: skipped exons
#' @export
#' @examples
#'
#' # make some mock data and run the function
#' gr <- create_mock_data(n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_se(n_events = 1)
#'
#' # this should find the skipped exon events we generated
#' find_se(gr, type = "boundary")
#'
#' # included exons: the same edit made to a down transcript
#' gr_ie <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_ie(n_events = 1)
#'
#' find_ie(gr_ie, type = "boundary")
#'
find_se <- function(
  gr,
  type = c("over", "boundary", "identical"),
  inverse = FALSE,
  ...
) {
  type <- match.arg(type)
  # if preprocessing didn't happen
  check_preprocessed(gr)
  # keep user's original metadata columns (minus preprocessing intermediates)
  keep_cols <- keep_cols(gr)
  if (inverse) {
    factor <- -1
    event_name <- "ie" # included exon
  } else {
    factor <- 1
    event_name <- "se" # skipped exon
  }

  matches <- find_candidates_and_flanks(gr, type, factor, ...)
  #check if early return is needed
  if (length(matches) == 0L) {
    return(GenomicRanges::GRanges())
  }
  #unlist results
  pos_tbl <- matches$pos_tbl
  cand_tbl <- matches$cand_tbl
  left_match_tbl <- matches$left_match_tbl
  right_match_tbl <- matches$right_match_tbl

  # join left and right by (cand_idx, tx_id), filter adjacent exons
  pairs <- dplyr::inner_join(
    left_match_tbl |> dplyr::select(cand_idx, tx_id, l, l_idx = pos_idx),
    right_match_tbl |> dplyr::select(cand_idx, tx_id, r, r_idx = pos_idx),
    by = c("cand_idx", "tx_id")
  ) |>
    # for SE/included exon, flanking exons must be
    # adjacent (rank difference of 1)
    dplyr::filter(abs(l - r) == 1) |>
    # neither matched partner exon may reach into the candidate: one fused
    # with a flank (retained intron) means the partner does not skip it
    dplyr::filter(
      pos_tbl$end[l_idx] < cand_tbl$start[cand_idx] |
        pos_tbl$start[l_idx] > cand_tbl$end[cand_idx],
      pos_tbl$end[r_idx] < cand_tbl$start[cand_idx] |
        pos_tbl$start[r_idx] > cand_tbl$end[cand_idx]
    ) |>
    dplyr::distinct(cand_idx, tx_id)

  if (nrow(pairs) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build result tibble: one row per (candidate, tx_event) pair
  hits_tbl <- cand_tbl[pairs$cand_idx, ] |>
    dplyr::mutate(event_type = event_name, event_tx_id = pairs$tx_id)
  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}

#' @rdname find_events
#' @export
find_skipped_exons <- find_se

#' @rdname find_events
#' @return `find_ie()`: included exons
#' @export
find_ie <- function(gr, type = c("over", "boundary", "identical"), ...) {
  find_se(gr, type, inverse = TRUE, ...)
}


#' @rdname find_events
#' @export
find_included_exons <- find_ie

# for find_cse
utils::globalVariables(c("n_block", "event_type"))

#' @rdname find_events
#' @return `find_cse()`: consecutive skipped exons, i.e. runs of two or more
#'   adjacent exons skipped together, one row per exon
#' @examples
#'
#' # an up transcript skips a run of two consecutive exons
#' gr_cse <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 5
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_cse(n_events = 1, n_skip = 2)
#'
#' find_cse(gr_cse)
#'
#' # find_se() only reports an exon skipped on its own, so finds nothing
#' find_se(gr_cse)
#'
#' @export
find_cse <- function(
  gr,
  type = c("over", "boundary", "identical"),
  inverse = FALSE,
  ...
) {
  type <- match.arg(type)
  # if preprocessing didn't happen
  check_preprocessed(gr)
  # keep user's original metadata columns (minus preprocessing intermediates)
  keep_cols <- keep_cols(gr)
  if (inverse) {
    factor <- -1
    event_name <- "cie" # consecutive included exons
  } else {
    factor <- 1
    event_name <- "cse" # consecutive skipped exons
  }

  blocks <- find_skip_blocks(gr, type, factor, ...)
  #check if early return is needed
  if (is.null(blocks)) {
    return(GenomicRanges::GRanges())
  }
  # a block of one exon is a plain se / ie, reported by find_se()
  hits_tbl <- blocks |>
    dplyr::filter(n_block >= 2) |>
    dplyr::mutate(event_type = event_name)

  if (nrow(hits_tbl) == 0L) {
    return(GenomicRanges::GRanges())
  }
  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}

#' @rdname find_events
#' @export
find_consecutive_skipped_exons <- find_cse

#' @rdname find_events
#' @return `find_cie()`: consecutive included exons
#' @examples
#'
#' # an up transcript includes a run of two exons that a down one skips
#' gr_cie <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 5
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_cie(n_events = 1, n_skip = 2)
#'
#' find_cie(gr_cie)
#'
#' @export
find_cie <- function(gr, type = c("over", "boundary", "identical"), ...) {
  find_cse(gr, type, inverse = TRUE, ...)
}

#' @rdname find_events
#' @export
find_consecutive_included_exons <- find_cie

# for find_mxe
utils::globalVariables(c(
  "cand_idx", "l", "r", "pos_row", ".pair_order", "event_type", "event_tx_id"
))

#' @rdname find_events
#' @return `find_mxe()`: mutually exclusive exons
#' @examples
#'
#' # detect mutually exclusive exons
#' gr_mx <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_mxe(n_events = 1)
#' 
#' find_mxe(gr_mx, type = "boundary")
#'
#' @export
find_mxe <- function(gr, type = c("over", "boundary", "identical"), ...) {
  type <- match.arg(type)
  # if preprocessing didn't happen
  check_preprocessed(gr)
  keep_cols <- keep_cols(gr)

  matches <- find_candidates_and_flanks(gr, type, 1, ...)

  #check if early return is needed
  if (length(matches) == 0L) {
    return(GenomicRanges::GRanges())
  }
  #unlist results
  pos_tbl <- matches$pos_tbl
  cand_tbl <- matches$cand_tbl
  left_match_tbl <- matches$left_match_tbl
  right_match_tbl <- matches$right_match_tbl

  # join left and right by (cand_idx, tx_id), filter for mx exons (l-r==2)
  pairs <- dplyr::inner_join(
    left_match_tbl |> dplyr::select(cand_idx, tx_id, l, l_idx = pos_idx),
    right_match_tbl |> dplyr::select(cand_idx, tx_id, r, r_idx = pos_idx),
    by = c("cand_idx", "tx_id")
  ) |>
    # for MX, flanking exons must have a gap of
    # exactly 2 (one exon in between)
    dplyr::filter(abs(l - r) == 2) |>
    dplyr::mutate(middle_rank = pmin(l, r) + 1L)

  # look up the middle pos exon for each pair
  pos_lookup <- pos_tbl |>
    dplyr::mutate(pos_row = dplyr::row_number()) |>
    dplyr::select(tx_id, exon_rank, pos_row)

  pairs <- pairs |>
    dplyr::inner_join(
      pos_lookup,
      by = c("tx_id", "middle_rank" = "exon_rank")
    ) |>
    # exclude pairs where the middle pos exon overlaps the candidate neg
    # exon at all — mutually exclusive exons are disjoint by definition, so
    # the middle exon must lie entirely before or after the candidate.
    # false positive 1: candidate neg exon (e.g. 21-25) is absent from some
    # pos txps but present in another (tx3). tx3 has flanking matches with
    # gap=2, and the middle pos exon IS the candidate — not a true MX pair.
    # false positive 2: the middle pos exon is the candidate with one boundary
    # shifted (e.g. 21-25 vs 23-25). Truncating an exon does not change how
    # many exons sit between the flanks, so the gap stays 2 and an
    # alternative 5'/3' splice site would otherwise be reported as MX too.
    # similar to filter by non overlapping middle pos exon
    # false positive 3: a matched flank pos exon fused with the candidate
    # (retained intron, e.g. 11-25 over flank 11-15 and candidate 21-25)
    # keeps the gap at 2 while the pos txp still contains the candidate.
    dplyr::filter(
      pos_tbl$end[pos_row] < cand_tbl$start[cand_idx] |
        pos_tbl$start[pos_row] > cand_tbl$end[cand_idx],
      pos_tbl$end[l_idx] < cand_tbl$start[cand_idx] |
        pos_tbl$start[l_idx] > cand_tbl$end[cand_idx],
      pos_tbl$end[r_idx] < cand_tbl$start[cand_idx] |
        pos_tbl$start[r_idx] > cand_tbl$end[cand_idx]
    )

  if (nrow(pairs) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build candidate hit rows
  cand_hits <- cand_tbl[pairs$cand_idx, ] |>
    dplyr::mutate(
      event_type = "mxe", # mutually exclusive exon
      event_tx_id = pairs$tx_id
    )

  # build middle pos exon hit rows
  pos_hits <- pos_tbl[pairs$pos_row, ] |>
    dplyr::mutate(
      event_type = "mxe", # mutually exclusive exon
      event_tx_id = cand_tbl$tx_id[pairs$cand_idx]
    )
  # interleave candidate and pos hits (cand1, pos1, cand2, pos2, ...)
  hits_tbl <- dplyr::bind_rows(cand_hits, pos_hits) |>
    dplyr::mutate(.pair_order = rep(seq_len(nrow(pairs)), 2)) |>
    dplyr::arrange(.pair_order) |>
    dplyr::select(-.pair_order)
  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}

#' @rdname find_events
#' @export
find_mutually_exclusive_exons <- find_mxe

# for find_ri
utils::globalVariables(c(
  "estimate", "intron_idx", "pos_idx", "gene_id_intron",
  "gene_id_pos", "tx_id_intron", "event_type", "event_tx_id"
))

#' @rdname find_events
#' @return `find_ri()`: retained introns
#' @examples
#'
#' # detect retained introns
#' gr_ri <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_ri(n_events = 1)
#' 
#' find_ri(gr_ri)
#'
#' # spliced introns: the same edit made to a down transcript, so the up
#' # transcripts splice out the intron it retains
#' gr_si <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_si(n_events = 1)
#'
#' find_si(gr_si)
#'
#' @export
find_ri <- function(gr, inverse = FALSE) {
  # if preprocessing didn't happen
  check_preprocessed(gr)
  keep_cols <- keep_cols(gr)
  if (inverse) {
    factor <- -1
    event_name <- "si" # spliced intron
  } else {
    factor <- 1
    event_name <- "ri" # retained intron
  }

  # find introns in the negative coef transcripts (positive when inverse)
  neg_exons <- gr |> dplyr::filter(sign(estimate) == -1 * factor)
  pos_exons <- gr |> dplyr::filter(sign(estimate) == 1 * factor)
  introns <- neg_exons |> find_introns()

  if (length(introns) == 0L || length(pos_exons) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # batch findOverlaps: intron must be fully within the pos exon
  hits <- GenomicRanges::findOverlaps(introns, pos_exons, type = "within")

  if (length(hits) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build match tibble from hits
  intron_tbl <- tibble::as_tibble(introns)
  pos_tbl <- tibble::as_tibble(pos_exons)

  match_tbl <- tibble::tibble(
    intron_idx = S4Vectors::queryHits(hits),
    pos_idx = S4Vectors::subjectHits(hits)
  ) |>
    dplyr::mutate(
      gene_id_intron = intron_tbl$gene_id[intron_idx],
      gene_id_pos = pos_tbl$gene_id[pos_idx],
      tx_id_intron = intron_tbl$tx_id[intron_idx]
    ) |>
    # restrict to same gene
    dplyr::filter(gene_id_intron == gene_id_pos) |>
    dplyr::distinct(pos_idx, tx_id_intron)

  if (nrow(match_tbl) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build result: one row per (pos exon, intron transcript) pair
  hits_tbl <- pos_tbl[match_tbl$pos_idx, ] |>
    dplyr::mutate(
      event_type = event_name,
      event_tx_id = match_tbl$tx_id_intron
    )

  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}

#' @rdname find_events
#' @export
find_retained_introns <- find_ri

#' @rdname find_events
#' @return `find_si()`: spliced introns
#' @export
find_si <- function(gr) {
  find_ri(gr, inverse = TRUE)
}

#' @rdname find_events
#' @export
find_spliced_introns <- find_si

# for find_alt_ss and find_alt_ts
utils::globalVariables(c(
  "estimate", "cand_idx", "pos_idx", "neg_idx", "tx_id_neg", "event_type",
  "event_tx_id", "on_minus", "is_first", "is_last", "site_is_start",
  "match_start", "match_end", "site_matches", "pos_start", "pos_end",
  "neg_start", "neg_end", "pos_flank_idx", "neg_flank_idx", "site_exists",
  "pos_flank_clear", "neg_flank_clear"
))

#' @rdname find_events
#' @param by_start If TRUE, detects a5ss (same exon start, different end).
#' If FALSE, detects a3ss (same end, different start).
#' @return `find_alt_ss()`: alternative splice sites
#' @noRd 
find_alt_ss <- function(gr, by_start = TRUE) {
  # if preprocessing didn't happen
  check_preprocessed(gr)
  keep_cols <- keep_cols(gr)

  event_name <- if (by_start) "a5ss" else "a3ss"

  # separate positive and negative exons
  pos_exons <- gr |> dplyr::filter(sign(estimate) == 1)
  neg_exons <- gr |> dplyr::filter(sign(estimate) == -1)

  # batch findOverlaps: every pos exon against every neg exon it overlaps
  # (strand-aware). there is deliberately no test here for a pos exon
  # being identical to a neg exon. an identical pair has both boundaries
  # in common and is dropped pair by pair by the `site_matches` filter
  # below. removing such an exon up front, against every neg exon of the
  # gene, also threw away its events against the *other* neg isoforms --
  # and only on the pos side, so the result depended on which transcript
  # was up.
  hits <- GenomicRanges::findOverlaps(pos_exons, neg_exons)

  if (length(hits) == 0L) {
    return(GenomicRanges::GRanges())
  }

  pos_tbl <- tibble::as_tibble(pos_exons)
  neg_tbl <- tibble::as_tibble(neg_exons)

  # this call only cares about one splice site: the donor for a5ss, the
  # acceptor for a3ss. its flank is the exon on the other side of the
  # intron that the site borders, in the exon's own transcript: the next
  # exon (rank k + 1) for the donor, the previous one (rank k - 1) for the
  # acceptor. exon_rank follows transcription, so this is the same on
  # both strands. the flank is looked up by key, as
  # candidates_by_presence() does for the flanks of a skipped exon.
  # an exon with no such flank gets NA: a last exon has no donor and a
  # first exon no acceptor.
  rank_step <- if (by_start) 1L else -1L
  pos_flank <- match(
    paste0(pos_tbl$tx_id, "-", pos_tbl$exon_rank + rank_step), pos_tbl$key
  )
  neg_flank <- match(
    paste0(neg_tbl$tx_id, "-", neg_tbl$exon_rank + rank_step), neg_tbl$key
  )

  # one row per (pos exon, neg exon) pair, with the checks as columns
  match_tbl <- tibble::tibble(
    pos_idx = S4Vectors::queryHits(hits),
    neg_idx = S4Vectors::subjectHits(hits)
  ) |>
    # restrict to same gene
    dplyr::filter(pos_tbl$gene_id[pos_idx] == neg_tbl$gene_id[neg_idx]) |>
    dplyr::mutate(
      pos_start = pos_tbl$start[pos_idx],
      pos_end = pos_tbl$end[pos_idx],
      neg_start = neg_tbl$start[neg_idx],
      neg_end = neg_tbl$end[neg_idx],
      # which boundary carries the donor depends on the strand: on "+" the
      # exon end is the donor (5' splice site) and the start the acceptor,
      # on "-" transcription runs the other way and the two swap. the
      # overlaps are strand-aware, so the pos exon's strand is also its
      # partner's. "*" falls through as "+". nothing here looks at the
      # *other* boundary, so an exon that moved both is reported by
      # find_a5ss() and find_a3ss() alike.
      on_minus = as.character(pos_tbl$strand[pos_idx]) == "-",
      site_is_start = xor(!by_start, on_minus),
      site_matches = dplyr::if_else(
        site_is_start, pos_start == neg_start, pos_end == neg_end
      ),
      pos_flank_idx = pos_flank[pos_idx],
      neg_flank_idx = neg_flank[neg_idx],
      # the site exists on both sides of the pair. checking the pos exon
      # alone would compare a real splice site against the partner's
      # transcription start / end -- find_atss() / find_ates() report
      # those -- and make the result depend on which transcript is up
      site_exists = !is.na(pos_flank_idx) & !is.na(neg_flank_idx),
      # neither flank may reach into the partner exon. if one does, the
      # partner spans the intron at this site (find_ri() / find_si()) and
      # the two boundaries differ because of that intron, not because a
      # splice site moved. same test as find_se() applies to its flanks.
      # the boundary on the other side of the exon is not affected, so an
      # exon that retains an intron *and* moves its outer splice site is
      # still reported
      pos_flank_clear = pos_tbl$end[pos_flank_idx] < neg_start |
        pos_tbl$start[pos_flank_idx] > neg_end,
      neg_flank_clear = neg_tbl$end[neg_flank_idx] < pos_start |
        neg_tbl$start[neg_flank_idx] > pos_end,
      tx_id_neg = neg_tbl$tx_id[neg_idx]
    ) |>
    dplyr::filter(
      site_exists,
      # the site moved
      !site_matches,
      # and it does not face a retained intron
      pos_flank_clear,
      neg_flank_clear
    )

  if (nrow(match_tbl) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build result: one row per (pos exon, neg transcript) pair
  hits_tbl <- pos_tbl[match_tbl$pos_idx, ] |>
    dplyr::mutate(event_type = event_name, event_tx_id = match_tbl$tx_id_neg)
  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}


#' @rdname find_events
#' @return `find_a5ss()`: alternative 5' splice sites
#' @examples
#'
#' # detect alternative 5' splice sites
#' gr_a5 <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_a5ss(n_events = 1)
#' 
#' find_a5ss(gr_a5)
#'
#' @export
find_a5ss <- function(gr) {
  find_alt_ss(gr, by_start = TRUE)
}

#' @rdname find_events
#' @export
find_alternative_5_prime_splice_sites <- find_a5ss

#' @rdname find_events
#' @return `find_a3ss()`: alternative 3' splice sites
#' @examples
#'
#' # detect alternative 3' splice sites
#' gr_a3 <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_a3ss(n_events = 1)
#' find_a3ss(gr_a3)
#'
#' @export
find_a3ss <- function(gr) {
  find_alt_ss(gr, by_start = FALSE)
}

#' @rdname find_events
#' @export
find_alternative_3_prime_splice_sites <- find_a3ss

#' Find alternative transcription start / end sites
#'
#' Unlike the splice-site finders this does not go through overlaps at
#' all: it takes the first (or last) exon of every transcript and simply
#' compares where transcription begins (or ends).
#'
#' @param gr A preprocessed GRanges object
#' @param at_start If TRUE, compares the first exon of each transcript
#'   (atss); if FALSE, the last exon (ates).
#' @return A GRanges of detected events
#' @noRd
find_alt_ts <- function(gr, at_start = TRUE) {
  # if preprocessing didn't happen
  check_preprocessed(gr)
  keep_cols <- keep_cols(gr)

  event_name <- if (at_start) "atss" else "ates"

  # flag each transcript's first and last exon, exactly as find_alt_ss()
  # does -- but there the flags only *veto* a label, while here they
  # select which exons are considered at all. min/max rather than
  # 1/nexons so that CDS-style offset ranks still work.
  gr_flagged <- gr |>
    dplyr::group_by(tx_id) |>
    dplyr::mutate(
      is_first = exon_rank == min(exon_rank),
      is_last = exon_rank == max(exon_rank)
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(if (at_start) is_first else is_last)

  # separate positive and negative exons
  pos_exons <- gr_flagged |> dplyr::filter(sign(estimate) == 1)
  neg_exons <- gr_flagged |> dplyr::filter(sign(estimate) == -1)

  # candidates: every terminal pos exon. unlike find_alt_ss() there is no
  # overlap requirement and no identity test -- an alternative start / end site
  # can sit anywhere in the gene, so a first exon that does not touch its
  # partner at all still counts.
  if (length(pos_exons) == 0L || length(neg_exons) == 0L) {
    return(GenomicRanges::GRanges())
  }

  cand_tbl <- tibble::as_tibble(pos_exons)
  neg_tbl <- tibble::as_tibble(neg_exons)

  # index pairs: every candidate against every negative terminal exon of
  # the same gene. this is what findOverlaps() supplies in find_alt_ss();
  # with no overlap requirement the pairing is a join on gene_id, which
  # also applies the same-gene restriction that find_alt_ss() has to
  # filter for afterwards.
  hits <- dplyr::inner_join(
    cand_tbl |>
      dplyr::mutate(cand_idx = dplyr::row_number()) |>
      dplyr::select(cand_idx, gene_id),
    neg_tbl |>
      dplyr::mutate(neg_idx = dplyr::row_number()) |>
      dplyr::select(neg_idx, gene_id),
    by = "gene_id",
    relationship = "many-to-many"
  )

  if (nrow(hits) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build match tibble with boundary checks
  match_tbl <- tibble::tibble(
    cand_idx = hits$cand_idx,
    neg_idx = hits$neg_idx
  ) |>
    dplyr::mutate(
      match_start = cand_tbl$start[cand_idx] == neg_tbl$start[neg_idx],
      match_end = cand_tbl$end[cand_idx] == neg_tbl$end[neg_idx],
      # which boundary carries the transcription start depends on the
      # strand: on "+" transcription begins at the exon start and ends at
      # the exon end, on "-" the two swap. "*" falls through as "+".
      on_minus = as.character(cand_tbl$strand[cand_idx]) == "-",
      tx_id_neg = neg_tbl$tx_id[neg_idx]
    )

  match_tbl <- match_tbl |>
    dplyr::mutate(
      # this call only cares about one boundary: the  start
      # for atss, the end for ates. the same line in
      # find_alt_ss() reads xor(!by_start, on_minus), because there the
      # a5ss donor is the exon *end* on "+" rather than the start.
      site_is_start = xor(at_start, on_minus),
      site_matches = dplyr::if_else(site_is_start, match_start, match_end)
    ) |>
    dplyr::filter(
      # the site moved
      !site_matches
    )

  if (nrow(match_tbl) == 0L) {
    return(GenomicRanges::GRanges())
  }

  # build result: one row per (candidate, negative terminal exon)
  hits_tbl <- cand_tbl[match_tbl$cand_idx, ] |>
    dplyr::mutate(event_type = event_name, event_tx_id = match_tbl$tx_id_neg)
  # convert back to GRanges for return
  tbl_to_granges(hits_tbl, keep_cols, gr)
}

#' @rdname find_events
#' @return `find_atss()`: alternative transcription start sites — first
#'   exons that begin transcription at a different coordinate
#' @examples
#'
#' # detect alternative transcription start sites
#' gr_atss <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_atss(n_events = 1)
#'
#' find_atss(gr_atss)
#'
#' @export
find_atss <- function(gr) {
  find_alt_ts(gr, at_start = TRUE)
}

#' @rdname find_events
#' @export
find_alternative_transcription_start_sites <- find_atss

#' @rdname find_events
#' @return `find_ates()`: alternative transcription end sites — last
#'   exons that end transcription at a different coordinate
#' @examples
#'
#' # detect alternative transcription end sites
#' gr_ates <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_ates(n_events = 1)
#'
#' find_ates(gr_ates)
#'
#' @export
find_ates <- function(gr) {
  find_alt_ts(gr, at_start = FALSE)
}

#' @rdname find_events
#' @export
find_alternative_transcription_end_sites <- find_ates

#' @rdname find_events
#' @param verbose If TRUE, prints progress messages. Default TRUE.
#' @return `find_all_events()`: all detected events
#' 
#' @examples
#'
#' # detect all event types at once
#' gr_all <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_se(n_events = 1)
#'
#' find_all_events(gr_all, type = "boundary", verbose = FALSE)
#'
#' @export
find_all_events <- function(
  gr,
  type = c("over", "boundary", "identical"),
  verbose = TRUE,
  ...
) {
  type <- match.arg(type)
  check_preprocessed(gr)
  msg <- if (verbose) message else function(...) invisible (NULL)

  results <- list()

  msg("Calculating skipped exon events...")
  results$se <- find_se(gr, type, ...)

  msg("Calculating included exon events...")
  results$ie <- find_ie(gr, type, ...)

  msg("Calculating consecutive skipped exon events...")
  results$cse <- find_cse(gr, type, ...)

  msg("Calculating consecutive included exon events...")
  results$cie <- find_cie(gr, type, ...)

  msg("Calculating mutually exclusive exon events...")
  results$mx <- find_mxe(gr, type, ...)

  msg("Calculating retained intron events...")
  results$ri <- find_ri(gr)

  msg("Calculating spliced intron events...")
  results$si <- find_si(gr)

  msg("Calculating alternative 5' splice site events...")
  results$a5ss <- find_a5ss(gr)

  msg("Calculating alternative 3' splice site events...")
  results$a3ss <- find_a3ss(gr)

  msg("Calculating alternative transcription start site events...")
  results$atss <- find_atss(gr)

  msg("Calculating alternative transcription end site events...")
  results$ates <- find_ates(gr)

  # keep only non-empty results
  results <- Filter(function(x) length(x) > 0L, results)

  if (length(results) == 0L) {
    msg("No events detected.")
    return(GenomicRanges::GRanges())
  }

  combined <- do.call(plyranges::bind_ranges, results)
  msg("Done! ", length(combined), " events detected.")
  combined
}

#' Add a transcript-pair column to splicelogic events
#'
#' Labels each event with its unordered transcript pair, e.g. `"tx_0-tx_5"`,
#' so events reported from either transcript land in the same group. Use it
#' with `group_by(tx_pair)` to find complex events, where one isoform switch
#' combines several differences, e.g. a skipped exon together with an
#' alternative 3' splice site.
#'
#' @param events A GRanges returned by [find_all_events()] or any `find_*()`
#'   function.
#' @param sep Separator between the two transcript ids. Default `"-"`.
#'
#' @return `events` with a new `tx_pair` metadata column, the two
#'   transcript ids sorted and joined by `sep`. An existing `tx_pair`
#'   column is overwritten.
#'
#' @seealso [plot_transcripts_by_pair()] to plot each pair.
#'
#' @examples
#' exons <- create_mock_data(
#'   n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
#' ) |>
#'   preprocess(coef_col = "estimate") |>
#'   generate_se(n_events = 1) |>
#'   generate_a3ss(n_events = 1)
#'
#' events <- find_all_events(exons, verbose = FALSE)
#'
#' # number of events and event types per transcript pair
#' events |>
#'   add_tx_pair() |>
#'   dplyr::group_by(tx_pair) |>
#'   dplyr::summarise(
#'     n = plyranges::n(),
#'     types = paste(sort(unique(event_type)), collapse = "+")
#'   )
#'
#' @export
add_tx_pair <- function(events, sep = "-") {
  if (!methods::is(events, "GRanges")) {
    stop("'events' must be a GRanges returned by a find_*() function.")
  }
  if (!is.character(sep) || length(sep) != 1L || is.na(sep)) {
    stop("'sep' must be a single string.")
  }
  mc <- GenomicRanges::mcols(events)
  # a finder with no hits returns a bare GRanges(), without any mcols
  if (length(events) == 0L) {
    mc$tx_pair <- character(0)
    GenomicRanges::mcols(events) <- mc
    return(events)
  }
  missing_cols <- setdiff(c("tx_id", "event_tx_id"), names(mc))
  if (length(missing_cols) > 0L) {
    stop(
      "'events' is missing column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }
  a <- as.character(mc$tx_id)
  b <- as.character(mc$event_tx_id)
  mc$tx_pair <- paste0(pmin(a, b), sep, pmax(a, b))
  GenomicRanges::mcols(events) <- mc
  events
}
