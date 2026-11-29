# for compute_matches
utils::globalVariables(c("."))

#' Takes a GRanges object and left/right exons to compute matches.
#' i.e takes the pos_exons (GRanges) and left and right exons and returns
#' a tibble that is the same as pos_exons but with two additional columns
#' 'match_left' and 'match_right' indicating whether each exon matches the left
#' and right exons respectively. The matching is done based on the 'type'
#' parameter which can be "identical", "over", or "boundary".
#' @param gr A GRanges object with exon annotations
#' @param left_exon A GRanges object with left exon(s) to match
#' @param right_exon A GRanges object with right exon(s) to match
#' @param type The type of overlap to consider when identifying matches.
#' @return A tibble created from gr with two additional columns:
#' 'match_left' and 'match_right' indicating the number of overlaps with
#' the left and right exons, respectively.
#' @importFrom magrittr %>%
#' @importFrom GenomicRanges start end
#' @noRd
compute_matches <- function(
  gr,
  left_exon,
  right_exon,
  type = c("over", "boundary", "identical")
) {
  type <- match.arg(type)
  gr_matched <- switch(
    type,
    "over" = {
      gr %>%
        dplyr::mutate(
          match_left = IRanges::overlapsAny(., left_exon),
          match_right = IRanges::overlapsAny(., right_exon)
        ) |>
        tibble::as_tibble()
    },
    "identical" = {
      gr %>%
        dplyr::mutate(
          match_left = . == left_exon,
          match_right = . == right_exon
        ) |>
        tibble::as_tibble()
    },
    "boundary" = {
      gr %>%
        dplyr::mutate(
          match_left = GenomicRanges::end(.) %in% 
            GenomicRanges::end(left_exon),
          match_right = GenomicRanges::start(.) %in%
            GenomicRanges::start(right_exon)
        ) |>
        tibble::as_tibble()
    }
  )
  return(gr_matched)
}

#' Filter candidates that do not overlap any pos_exons, and are internal
#' Then get the left and right exons for each candidate
#' Return a named list with three GRanges objects:
#' candidates, left_exons, right_exons
#' @param neg_exons A GRanges object with candidate
#' negative exons (neg_exons)
#' @param pos_exons A GRanges object with positive exons
#' @param gr The original GRanges object with all exons
#' (for looking up left/right)
#' @param type The type of overlap to consider when
#' identifying matches.
#' @return A named list with three GRanges objects:
#' candidates, left_exons, right_exons
#' candidates, left_exons, right_exons are all from neg_exons set
#' @noRd
candidates_by_non_overlap_directed <- function(neg_exons, pos_exons, gr, type) {
  # filter candidates that do not overlap any pos_exons
  candidates <- neg_exons |>
    plyranges::filter_by_non_overlaps_directed(pos_exons)

  # early return: no candidates -> empty list with GRanges objects
  if (length(candidates) == 0L) {
    return(list(
      candidates = candidates,
      left_exons = GenomicRanges::GRanges(),
      right_exons = GenomicRanges::GRanges()
    ))
  }
  # filter candidates that are internal (have both left and right exons)
  candidates <- candidates |>
    dplyr::filter(internal) #internal col is added in preprocess

  # keys of exons to the left and right of candidates
  # TO DO: check if this works for - strand.
  # ie would the left exon be exon_rank +1?
  left_keys <- paste0(candidates$tx_id, "-", candidates$exon_rank - 1L)
  right_keys <- paste0(candidates$tx_id, "-", candidates$exon_rank + 1L)

  # get the actual exons for the candidates (preserves order)
  # exon to the left of the candidates from neg_exons set
  left_exons <- gr |> dplyr::slice(match(left_keys, key))
  # exon to the right of the candidates from neg_exons set
  right_exons <- gr |> dplyr::slice(match(right_keys, key))

  # returns a list of GRanges of same length:
  # ‘candidates’ - neg exons not overlapping pos, internal
  # ‘left_exons’ - left exons of candidates
  # ‘right_exons’ - right exons of candidates
  list(
    candidates = candidates,
    left_exons = left_exons,
    right_exons = right_exons
  )
}

# for match_left_right
utils::globalVariables(c("match_left", "match_right", "tx_id", "exon_rank"))

#' For a given candidate exon, find matching left and right
#' exons in pos_exons
#'
#' @param pos_exons A GRanges object with positive exons (pos_exons)
#' @param left_exon A GRanges object with the left exon to match
#' @param right_exon A GRanges object with the right exon to match
#' @param type The type of overlap to consider when identifying matches.
#' @return A list with two tibbles: left_tbl and right_tbl
#' @noRd
match_left_right <- function(pos_exons, left_exon, right_exon, type) {
  # check for matches to left and right exons in the pos_exons set
  pos_exons_matched <- compute_matches(
    pos_exons,
    left_exon = left_exon,
    right_exon = right_exon,
    type = type
  )
  # filter and get left/right matched exons (tx_id, exon_rank) as tibbles
  left_tbl <- pos_exons_matched |>
    dplyr::filter(match_left == TRUE) |>
    dplyr::distinct(tx_id, exon_rank) |>
    dplyr::rename(l = exon_rank)

  right_tbl <- pos_exons_matched |>
    dplyr::filter(match_right == TRUE) |>
    dplyr::distinct(tx_id, exon_rank) |>
    dplyr::rename(r = exon_rank)
  # returns a list with two tibbles: left_tbl and right_tbl
  # left_tbl: tx_id, l (exon_rank)
  # right_tbl: tx_id, r (exon_rank)
  # there are as many rows as there are matches between 1 candidate
  # and all the isoforms in pos_exons
  list(
    left_tbl = left_tbl,
    right_tbl = right_tbl
  )
}


# for find_introns
utils::globalVariables(c("gene_id", "intron_start", "intron_end"))

#' function to find introns given a GRanges object of exons
#' @param gr A GRanges object with metadata columns:
#' 'exon_rank', 'gene_id', 'tx_id', and 'estimate'.
#' @return A GRanges object with introns as ranges and
#' metadata (tx_id, gene_id)
#' @noRd
find_introns <- function(gr) {
  gr <- gr |> dplyr::arrange(tx_id, start)
  gr <- gr |> dplyr::arrange(tx_id, start)
  # introns are between exons - use the start of the next
  # exon and the end of the current exon to define start/end
  gr <- gr |>
    dplyr::group_by(gene_id, tx_id) |>
    dplyr::mutate(
      intron_start = end + 1L,
      intron_end = dplyr::lead(start) - 1L
    ) |>
    dplyr::filter(
      !is.na(intron_start) & !is.na(intron_end) & intron_end >= intron_start
    ) |>
    dplyr::ungroup()
  # create a GRanges object for the introns with the same
  # metadata as the tx_id and gene_id they belong to
  GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(gr),
    ranges = IRanges::IRanges(start = gr$intron_start, end = gr$intron_end),
    strand = GenomicRanges::strand(gr),
    gene_id = gr$gene_id,
    tx_id = gr$tx_id,
    estimate = gr$estimate,
    # rep() so that the no introns found case returns an
    # empty GRanges with the same metadata columns
    intron = rep(TRUE, length(gr))
  )
}
# for candidates_by_presence
utils::globalVariables(c("overlap_count", "n_txp_pos"))

#’ Filter candidates based on their presence in transcripts
#' Then get the left and right exons for each candidate
#' Return a named list with three tibbles: candidates, left_exons, right_exons
#' @param gr A GRanges object with all exons
#' @param neg_exons A GRanges object with negative coefficient exons
#' @param pos_exons A GRanges object with positive coefficient exons
#' @return A named list with three granges: candidates, left_exons, right_exons
#' candidates, left_exons, right_exons are all from neg_exons set
#' @noRd
candidates_by_presence <- function(gr, neg_exons, pos_exons) {
  pos_exons <- pos_exons |>
    dplyr::group_by(gene_id) |>
    dplyr::mutate(n_txp_pos = dplyr::n_distinct(tx_id)) |>
    dplyr::ungroup()

  # rename seqnames to gene_id auxiliarily to make sure overlaps are
  # counted within each gene: exons of different genes then sit on
  # different "chromosomes" and can never be paired at all.
  # counting genome-wide would let a neighbouring or antisense gene
  # inflate overlap_count and silently drop a true candidate below.
  gene_levels <- union(
    as.character(neg_exons$gene_id),
    as.character(pos_exons$gene_id)
  )
  neg_exons_aux <- GenomicRanges::GRanges(
    factor(as.character(neg_exons$gene_id), gene_levels),
    IRanges::ranges(neg_exons),
    GenomicRanges::strand(neg_exons)
  )
  pos_exons_aux <- GenomicRanges::GRanges(
    factor(as.character(pos_exons$gene_id), gene_levels),
    IRanges::ranges(pos_exons),
    GenomicRanges::strand(pos_exons)
  )

  # split into one item per positive transcript so that the count is of
  # transcripts containing the exon, not of overlapping exons. a transcript
  # that splices an intron inside the candidate contributes two exons and
  # would otherwise push overlap_count / n_txp_pos to 1 or above, silently
  # dropping a true candidate. with this, count < n_txp_pos reads exactly
  # as "at least one positive isoform does not contain this exon".
  pos_by_tx_aux <- S4Vectors::split(
    pos_exons_aux, #GRanges object
    factor(pos_exons$tx_id, levels = unique(pos_exons$tx_id))
  ) # output is GRangesList of lenght = n of pos transcripts

  count <- neg_exons_aux |>
    plyranges::count_overlaps_directed(pos_by_tx_aux)

  candidates <- neg_exons |>
    dplyr::mutate(
      overlap_count = count,
      n_txp_pos = pos_exons$n_txp_pos[match(gene_id, pos_exons$gene_id)]
    ) |>
    dplyr::filter(internal & (overlap_count / n_txp_pos) < 1)
    
  # early return: no candidates -> empty list with GRanges objects
  if (length(candidates) == 0L) {
    return(list(
      candidates = candidates,
      left_exons = GenomicRanges::GRanges(),
      right_exons = GenomicRanges::GRanges()
    ))
  }
  # keys of the two rank-adjacent flanks of each candidate. "left" and
  # "right" follow exon_rank, not the genome: on "-" the rank k - 1 exon
  # sits to the genomic right, so the two are swapped there. "over" and
  # "identical" are symmetric and find_se / find_mxe filter on
  # abs(l - r), so they do not care; "boundary" does, and
  # find_matches_batch picks the inner boundary from the rank-named side
  # plus the strand. the
  # minus-strand test in test_find_events.R covers all three match types.
  left_keys <- paste0(candidates$tx_id, "-", candidates$exon_rank - 1L)
  right_keys <- paste0(candidates$tx_id, "-", candidates$exon_rank + 1L)

  # get the actual exons for the candidates (preserves order)
  # exon to the left of the candidates from neg_exons set
  left_exons <- neg_exons |> dplyr::slice(match(left_keys, key))
  # exon to the right of the candidates from neg_exons set
  right_exons <- neg_exons |> dplyr::slice(match(right_keys, key))

  # returns a list of GRanges of same length:
  # ‘candidates’ - neg exons not overlapping any pos exons & are internal
  # ‘left_exons’ - left exons of candidates
  # ‘right_exons’ - right exons of candidates
  list(
    candidates = candidates,
    left_exons = left_exons,
    right_exons = right_exons
  )
}

# for find_matches_batch
utils::globalVariables(c("queryHits", "subjectHits"))

#' Batch find overlaps between query and subject GRanges based on match type
#' @param query A GRanges object (e.g. pos_exons)
#' @param subject A GRanges object (e.g. all left or right
#' exons from the candidates (neg exons set))
#' @param type Match type: "over" for any overlap, "identical" for exact
#'   match, "boundary" for a shared inner boundary (the splice site facing
#'   the candidate)
#' @param side Which flank `subject` holds, "left" (rank k - 1) or
#'   "right" (rank k + 1). Required for `type = "boundary"`, ignored
#'   otherwise.
#' @return A Hits object with queryHits and subjectHits indices
#' @noRd
find_matches_batch <- function(
  query,
  subject,
  type = c("over", "boundary", "identical"),
  side = NULL,
  ...
) {
  type <- match.arg(type)
  switch(
    type,
    "over" = {
      GenomicRanges::findOverlaps(query, subject, ...)
    },
    "identical" = {
      # exact coordinate match
      GenomicRanges::findOverlaps(query, subject, type = "equal", ...)
    },
    "boundary" = {
      if (is.null(side)) {
        stop("`side` must be \"left\" or \"right\" for type = \"boundary\"")
      }
      side <- match.arg(side, c("left", "right"))
      # match on the flank's inner boundary, the splice site facing the
      # candidate: the donor of the left flank (rank k - 1) and the
      # acceptor of the right flank (rank k + 1). the donor is the exon
      # end on "+" but the start on "-" ("*" is treated as "+"), so the
      # coordinate compared depends on both the side and the strand
      on_minus <- as.character(GenomicRanges::strand(subject)) == "-"
      q_start <- IRanges::start(query)
      q_end <- IRanges::end(query)
      s_start <- IRanges::start(subject)
      s_end <- IRanges::end(subject)
      hits_start <- GenomicRanges::findOverlaps(query, subject, ...) |>
        S4Vectors::as.data.frame() |>
        dplyr::filter(
          dplyr::if_else(
            (side == "left") != on_minus[subjectHits],
            q_end[queryHits] == s_end[subjectHits],
            q_start[queryHits] == s_start[subjectHits]
          )
        )
      S4Vectors::Hits(
        from = hits_start$queryHits,
        to = hits_start$subjectHits,
        nLnode = length(query),
        nRnode = length(subject),
        sort.by.query = TRUE
      )
    }
  )
}

# for find_candidates_and_flanks
utils::globalVariables(c("estimate", "pos_idx", "gene_id_pos", "cand_idx"))

#' Find candidates and build flanking match tables
#' for skipped/MX exon detection
#'
#' Shared setup for find_se and find_mxe:
#' splits pos/neg exons, finds candidates, runs batch
#' overlap matching, and gene-filters the results.
#'
#' @param gr A preprocessed GRanges object
#' @param type Match type passed to find_matches_batch
#' @param factor Sign multiplier: 1 for normal, -1 for
#'   inverse (included exons)
#' @param ... Passed to find_matches_batch, and from there to
#'   GenomicRanges::findOverlaps
#' @return A named list with pos_tbl, cand_tbl, left_match_tbl,
#'   right_match_tbl tibbles for downstream processing.
#'   Returns NULL if no candidates are found.
#' @noRd
find_candidates_and_flanks <- function(
  gr,
  type,
  factor,
  ...
) {
  # separate positive and negative exons
  pos_exons <- gr |> dplyr::filter(sign(estimate) == 1 * factor)
  neg_exons <- gr |> dplyr::filter(sign(estimate) == -1 * factor)

  # candidates_by_presence returns GRanges
  filter_results <- candidates_by_presence(gr, neg_exons, pos_exons)

  candidates <- filter_results$candidates
  left_exons <- filter_results$left_exons
  right_exons <- filter_results$right_exons

  #early return: no candidates -> empty list
  if (length(candidates) == 0L) {
    return(list())
  }

  left_hits <- find_matches_batch(
    pos_exons, left_exons, type, side = "left", ...
  )
  right_hits <- find_matches_batch(
    pos_exons, right_exons, type, side = "right", ...
  )
  pos_tbl <- tibble::as_tibble(pos_exons)
  cand_tbl <- tibble::as_tibble(candidates)
  cand_tbl$cand_idx <- seq_len(nrow(cand_tbl))

  left_match_tbl <- build_flank_match_tbl(left_hits, pos_tbl) |>
    dplyr::rename(l = exon_rank)
  right_match_tbl <- build_flank_match_tbl(right_hits, pos_tbl) |>
    dplyr::rename(r = exon_rank)

  # restrict matches to same gene as candidate
  left_match_tbl <- left_match_tbl |>
    dplyr::filter(gene_id_pos == cand_tbl$gene_id[cand_idx])
  right_match_tbl <- right_match_tbl |>
    dplyr::filter(gene_id_pos == cand_tbl$gene_id[cand_idx])

  list(
    pos_tbl = pos_tbl,
    cand_tbl = cand_tbl,
    left_match_tbl = left_match_tbl,
    right_match_tbl = right_match_tbl
  )
}

#' Get user's metadata column names from a preprocessed GRanges
#' @param gr A preprocessed GRanges object
#' @return Character vector of column names excluding internal
#'   preprocessing columns
#' @noRd
keep_cols <- function(gr) {
    setdiff(names(GenomicRanges::mcols(gr)), c("key", "nexons", "internal"))
}

# for tbl_to_granges
utils::globalVariables(c("tx_id", "estimate"))

#' @noRd
tbl_to_granges <- function(hits_tbl, keep_cols, gr) {
  # build per-tx_id lookup from gr - only keeping one row per tx_id
  # this asumes that the additional_columns values are the same for all exons
  # of a given tx_id ie they are transcript-level annotations
  tx_lookup_base <- tibble::as_tibble(gr) |>
    dplyr::distinct(tx_id, .keep_all = TRUE)

  # always add event_estimate from the tx_event transcript
  event_extra_cols <- "event_estimate"
  hits_tbl <- dplyr::left_join(
    hits_tbl,
    tx_lookup_base |>
      dplyr::select(tx_id, estimate) |>
      dplyr::rename(event_estimate = estimate),
    by = c("event_tx_id" = "tx_id")
  )
  # add any additional_columns, skipping estimate (already added above)
  add_cols <- setdiff(
    S4Vectors::metadata(gr)$additional_columns, "estimate"
  )
  if (length(add_cols) > 0) {
    hits_tbl <- dplyr::left_join(
      hits_tbl,
      tx_lookup_base |>
        dplyr::select(tx_id, dplyr::all_of(add_cols)) |>
        dplyr::rename_with(~paste0("event_", .), dplyr::all_of(add_cols)),
      by = c("event_tx_id" = "tx_id")
    )
    event_extra_cols <- c(event_extra_cols, paste0("event_", add_cols))
  }

  res <- GenomicRanges::GRanges(
    seqnames = hits_tbl$seqnames,
    ranges = IRanges::IRanges(
      start = hits_tbl$start, end = hits_tbl$end
    ),
    strand = hits_tbl$strand,
    hits_tbl |> dplyr::select(
      dplyr::all_of(keep_cols), event_type, event_tx_id,
      dplyr::all_of(event_extra_cols)
    )
  )
  # preserve seqinfo from input
  GenomicRanges::seqinfo(res) <- GenomicRanges::seqinfo(gr)
  # carry the user's coefficient name, used to label plot legends
  S4Vectors::metadata(res)$coef_col <- S4Vectors::metadata(gr)$coef_col
  res
}

#' @noRd
build_flank_match_tbl <- function(hits, pos_tbl) {
  tibble::tibble(
    pos_idx = S4Vectors::queryHits(hits),
    cand_idx = S4Vectors::subjectHits(hits)
  ) |>
    dplyr::mutate(
      tx_id = pos_tbl$tx_id[pos_idx],
      exon_rank = pos_tbl$exon_rank[pos_idx],
      gene_id_pos = pos_tbl$gene_id[pos_idx]
    )
}

# for find_skip_blocks
utils::globalVariables(c(
  "neg_tx", "pos_tx", "neg_rank", "pos_rank", "a", "b", "l", "r", "n_block",
  "pos_idx", "neg_idx", "event_tx_id", "exon_rank", "tx_id", "estimate"
))

#' Find blocks of consecutive exons that a partner transcript skips
#'
#' Generalises the flank lookup of find_candidates_and_flanks(). There the
#' flanks of a candidate are fixed at rank k - 1 and k + 1, so a candidate
#' whose neighbour is skipped as well never finds its flank. Here the flanks
#' are any two exons `a` < `b` of a neg transcript, and the exons between
#' them form a block that a pos transcript skips when
#' \itemize{
#'   \item `a` matches an exon `l` of the pos transcript as an upstream
#'     flank and `b` matches an exon `r` as a downstream flank, under `type`,
#'   \item `l` and `r` are rank-adjacent, i.e. the pos transcript splices
#'     straight from one flank to the other, and
#'   \item no exon between `a` and `b` overlaps any exon of the pos
#'     transcript.
#' }
#' A block of one exon is what find_se() reports; find_cse() keeps the
#' blocks of two or more. `a`, `b`, `l` and `r` are exon ranks, which follow
#' transcription, so nothing here depends on the strand beyond what
#' find_matches_batch() already handles for `type = "boundary"`.
#'
#' @param gr A preprocessed GRanges object
#' @param type Match type passed to find_matches_batch
#' @param factor Sign multiplier: 1 for skipped blocks, -1 for the inverse
#'   (included blocks)
#' @param ... Passed to find_matches_batch for the flanks, and from there
#'   to GenomicRanges::findOverlaps. Whether an exon inside a block is
#'   absent from the pos transcript is always a plain overlap test.
#' @return A tibble with one row per (exon in a block, pos transcript):
#'   the columns of the neg exon plus `event_tx_id` and `n_block`, the
#'   number of exons in its block. NULL if there are no pos or no neg exons.
#' @noRd
find_skip_blocks <- function(gr, type, factor, ...) {
  # separate positive and negative exons
  pos_exons <- gr |> dplyr::filter(sign(estimate) == 1 * factor)
  neg_exons <- gr |> dplyr::filter(sign(estimate) == -1 * factor)

  if (length(pos_exons) == 0L || length(neg_exons) == 0L) {
    return(NULL)
  }
  pos_tbl <- tibble::as_tibble(pos_exons)
  neg_tbl <- tibble::as_tibble(neg_exons)

  # one row per (pos exon, neg exon) hit, as transcript and rank. hits are
  # genome-wide, so they are restricted to the same gene here: every later
  # step is keyed by the (neg_tx, pos_tx) pair, which keeps an overlapping
  # gene from supplying a flank or from masking a skipped exon.
  pair_tbl <- function(hits) {
    tibble::tibble(
      pos_idx = S4Vectors::queryHits(hits),
      neg_idx = S4Vectors::subjectHits(hits)
    ) |>
      dplyr::filter(pos_tbl$gene_id[pos_idx] == neg_tbl$gene_id[neg_idx]) |>
      dplyr::transmute(
        neg_tx = neg_tbl$tx_id[neg_idx],
        neg_rank = neg_tbl$exon_rank[neg_idx],
        pos_tx = pos_tbl$tx_id[pos_idx],
        pos_rank = pos_tbl$exon_rank[pos_idx]
      )
  }

  # every neg exon as a possible upstream flank (a, matched to l) and as a
  # possible downstream flank (b, matched to r)
  left <- find_matches_batch(
    pos_exons, neg_exons, type, side = "left", ...
  ) |>
    pair_tbl() |>
    dplyr::rename(a = neg_rank, l = pos_rank)
  right <- find_matches_batch(
    pos_exons, neg_exons, type, side = "right", ...
  ) |>
    pair_tbl() |>
    dplyr::rename(b = neg_rank, r = pos_rank)
  # which neg exons each pos transcript overlaps at all
  present <- GenomicRanges::findOverlaps(pos_exons, neg_exons) |>
    pair_tbl() |>
    dplyr::distinct(neg_tx, neg_rank, pos_tx)

  # l and r rank-adjacent, as abs(l - r) == 1 in find_se(). written as two
  # equality joins so the work stays proportional to the number of matches
  # instead of pairing every left match with every right match.
  right_adjacent <- dplyr::bind_rows(
    right |> dplyr::mutate(l = r - 1L),
    right |> dplyr::mutate(l = r + 1L)
  )
  blocks <- dplyr::inner_join(
    left, right_adjacent,
    by = c("neg_tx", "pos_tx", "l"),
    relationship = "many-to-many"
  ) |>
    # at least one exon between the two flanks
    dplyr::filter(b - a >= 2) |>
    dplyr::distinct(neg_tx, pos_tx, a, b) |>
    # and none of the exons in between is present in the pos transcript
    dplyr::anti_join(
      present,
      by = dplyr::join_by(neg_tx, pos_tx, a < neg_rank, b > neg_rank)
    )

  # one row per exon inside a block
  neg_tbl |>
    dplyr::inner_join(
      blocks,
      by = dplyr::join_by(tx_id == neg_tx, exon_rank > a, exon_rank < b)
    ) |>
    dplyr::mutate(event_tx_id = pos_tx, n_block = b - a - 1L) |>
    dplyr::arrange(tx_id, event_tx_id, exon_rank) |>
    dplyr::select(-pos_tx, -a, -b)
}
