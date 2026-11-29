# Test for find_se from calc_logic.R
test_that("find_se works with se_mock_data and preprocess", {
  gr <- se_mock_data()
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_se(gr)
  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "se"))
})

# Test for find_se when exon_rank is offset (CDS-style ranges)
test_that("find_se detects a skipped exon when exon_rank starts at 2", {
  gr <- cds_mock_data()
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_se(gr)

  expect_s4_class(result, "GRanges")

  # tx 2 skips 31-35, which is exon_rank 5 of tx 1. This is only found
  # if 'internal' is computed relative to each transcript's own rank
  # range: the candidate is the second-to-last exon, which the old
  # 'exon_rank < nexons' form marked terminal and discarded.
  expect_equal(length(result), 1L)
  expect_equal(as.integer(GenomicRanges::start(result)), 31L)
  expect_equal(as.integer(GenomicRanges::end(result)), 35L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$tx_id), 1L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$exon_rank), 5L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$event_tx_id), 2L)
  expect_equal(as.character(GenomicRanges::mcols(result)$event_type), "se")
})

# Test for no event detected in skipped exon
test_that("find_se returns empty GRanges if no events", {
  gr <- no_event_mock_data() # no_event_mock_data has no mx events
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_se(gr)

  expect_s4_class(result, "GRanges")
  expect_equal(length(result), 0L)
})

# Test for skipped exon detection in mx_mock_data
test_that("find_se detects single skipped exon in mx_mock_data", {
  gr <- mx_mock_data()
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_se(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))

  # expect exactly one detected event on exon_rank = 5 of tx_id 1
  expect_equal(length(result), 1L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$tx_id), 1L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$exon_rank), 5L)
  expect_equal(as.character(GenomicRanges::mcols(result)$event_type), "se")
})


# Test for mutually exclusive detection in mx_mock_data
test_that("find_mxe detects mutually exclusive exons in mx_mock_data", {
  gr <- mx_mock_data()
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_mxe(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))

  # expect exactly one detected event on exon_rank = 5 of tx_id 1
  expect_equal(length(result), 4L)
  expect_equal(as.integer(GenomicRanges::mcols(result)$tx_id), c(1, 2, 1, 2))
  expect_equal(
    as.integer(GenomicRanges::mcols(result)$exon_rank),
    c(3, 3, 8, 7)
  )
  expect_equal(
    as.character(GenomicRanges::mcols(result)$event_type),
    rep("mxe", 4L)
  )
})

# Test that an alternative splice site is not also reported as MX
test_that("find_mxe ignores a middle exon overlapping the candidate", {
  # tx 1 is the anchor. tx 2 drops exon 3 entirely, which is what makes
  # 21-25 a candidate at all. tx 3 keeps exon 3 but shifts its start
  # (21-25 -> 23-25): truncating an exon does not change how many exons sit
  # between the flanks, so the gap stays 2 and, without the disjointness
  # check, tx 3 is reported as an MX partner as well as an a3ss.
  base <- data.frame(
    seqnames = "chr1",
    start = c(1, 11, 21, 31, 41),
    end = c(5, 15, 25, 35, 45),
    strand = "+",
    gene_id = 1
  )
  gr <- dplyr::bind_rows(
    base |> dplyr::mutate(tx_id = 1, estimate = -1, exon_rank = seq_len(5)),
    base[-3, ] |>
      dplyr::mutate(tx_id = 2, estimate = 1, exon_rank = seq_len(4)),
    base |>
      dplyr::mutate(
        tx_id = 3,
        estimate = 1,
        exon_rank = seq_len(5),
        start = replace(start, 3, 23)
      )
  ) |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")

  # tx 3's shifted exon is an alternative 3' splice site, not an MX pair
  expect_equal(length(find_mxe(gr)), 0L)

  a3ss <- find_a3ss(gr)
  expect_equal(length(a3ss), 1L)
  expect_equal(as.integer(GenomicRanges::start(a3ss)), 23L)
  expect_equal(as.integer(GenomicRanges::mcols(a3ss)$tx_id), 3L)

  # the genuine skipped exon in tx 2 is still detected
  se <- find_se(gr)
  expect_equal(length(se), 1L)
  expect_equal(as.integer(GenomicRanges::mcols(se)$event_tx_id), 2L)

  # the same holds when the donor moves instead of the acceptor
  # (21-25 -> 21-23): the check is on overlap, not on which boundary
  # shifted, so an a5ss is not reported as MX either
  gr_a5 <- dplyr::bind_rows(
    base |> dplyr::mutate(tx_id = 1, estimate = -1, exon_rank = seq_len(5)),
    base[-3, ] |>
      dplyr::mutate(tx_id = 2, estimate = 1, exon_rank = seq_len(4)),
    base |>
      dplyr::mutate(
        tx_id = 3,
        estimate = 1,
        exon_rank = seq_len(5),
        end = replace(end, 3, 23)
      )
  ) |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")

  expect_equal(length(find_mxe(gr_a5)), 0L)

  a5ss <- find_a5ss(gr_a5)
  expect_equal(length(a5ss), 1L)
  expect_equal(as.integer(GenomicRanges::end(a5ss)), 23L)
  expect_equal(as.integer(GenomicRanges::mcols(a5ss)$tx_id), 3L)
})

# Test for no event detected in mx
test_that("find_mxe returns empty GRanges if no events", {
  gr <- no_event_mock_data() # no_event_mock_data has no mx events
  gr <- preprocess(gr, coef_col = "estimate")
  result <- find_mxe(gr)

  expect_s4_class(result, "GRanges")
  expect_equal(length(result), 0L)
})

# Test for calc retained introns
test_that("find_ri test", {
  gr <- create_mock_data(3, 6, 3)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_ri(gr, n_events = 3)

  result <- find_ri(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "ri"))
})

# Test that find_si is find_ri with the up and down transcripts swapped
test_that("find_si reports the intron spliced out by an up transcript", {
  # split has the 16-20 intron, fused retains it in its 11-25 exon
  make_gr <- function(split_estimate) {
    dplyr::bind_rows(
      data.frame(
        start = c(1, 11, 21, 31), end = c(5, 15, 25, 35),
        tx_id = "split", estimate = split_estimate
      ),
      data.frame(
        start = c(1, 11, 31), end = c(5, 25, 35),
        tx_id = "fused", estimate = -split_estimate
      )
    ) |>
      dplyr::mutate(seqnames = "chr1", strand = "+", gene_id = "g1") |>
      dplyr::group_by(tx_id) |>
      dplyr::mutate(exon_rank = dplyr::row_number()) |>
      dplyr::ungroup() |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }

  # split is up: it splices out the intron that fused (down) retains
  gr <- make_gr(1)
  si <- find_si(gr)
  expect_equal(length(si), 1L)
  expect_equal(as.integer(GenomicRanges::start(si)), 11L)
  expect_equal(as.integer(GenomicRanges::end(si)), 25L)
  expect_equal(si$tx_id, "fused")
  expect_equal(si$event_tx_id, "split")
  expect_equal(si$event_type, "si")
  expect_equal(si$event_estimate, 1)
  expect_equal(length(find_ri(gr)), 0L)
  # the exons either side of the intron are not alternative splice sites
  # of the fused exon
  expect_equal(length(find_a5ss(gr)), 0L)
  expect_equal(length(find_a3ss(gr)), 0L)
  expect_equal(find_all_events(gr, verbose = FALSE)$event_type, "si")

  # split is down: the same exon is now a retained intron instead
  gr <- make_gr(-1)
  ri <- find_ri(gr)
  expect_equal(length(ri), 1L)
  expect_equal(as.integer(GenomicRanges::start(ri)), 11L)
  expect_equal(ri$tx_id, "fused")
  expect_equal(ri$event_type, "ri")
  expect_equal(length(find_si(gr)), 0L)
  expect_equal(find_all_events(gr, verbose = FALSE)$event_type, "ri")

  # generate_si fuses exons of a down transcript: find_si reports that
  # fused exon, from the down transcript, and find_ri finds nothing
  gr <- create_mock_data(3, 6, 3) |> generate_si(n_events = 3)
  si <- find_si(gr)
  expect_gt(length(si), 0L)
  expect_true(all(si$event_type == "si"))
  expect_true(all(si$estimate < 0))
  expect_true(all(si$event_estimate > 0))
  expect_equal(length(find_ri(gr)), 0L)
})

# an exon that retains an intron can also move its outer boundary, as in
# TMEM259-201 vs -209 (ENST00000333175 / ENST00000592590). only the outer
# boundaries of the group are compared, so the moved one is an a5ss / a3ss
# and the ones facing the intron are left to find_ri() / find_si().
test_that("a retained intron with a moved outer boundary is also alt ss", {
  # split has the 16-20 intron; fused retains it in 13-25, whose start
  # also moved from 11 to 13
  make_gr <- function(split_estimate, strand) {
    dplyr::bind_rows(
      data.frame(
        start = c(1, 11, 21, 31), end = c(5, 15, 25, 35),
        tx_id = "split", estimate = split_estimate
      ),
      data.frame(
        start = c(1, 13, 31), end = c(5, 25, 35),
        tx_id = "fused", estimate = -split_estimate
      )
    ) |>
      dplyr::mutate(seqnames = "chr1", strand = strand, gene_id = "g1") |>
      dplyr::group_by(tx_id) |>
      dplyr::mutate(
        exon_rank = dplyr::if_else(
          strand == "-",
          dplyr::row_number(dplyr::desc(start)),
          dplyr::row_number(start)
        )
      ) |>
      dplyr::ungroup() |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }

  # the start is the acceptor on "+" and the donor on "-"
  for (strand in c("+", "-")) {
    moved <- if (strand == "+") "a3ss" else "a5ss"
    other <- if (strand == "+") "a5ss" else "a3ss"
    find_moved <- if (strand == "+") find_a3ss else find_a5ss
    find_other <- if (strand == "+") find_a5ss else find_a3ss

    # split is up: fused splices the intron back in (si), and split's
    # 11-15 uses a different outer site than fused's 13-25
    gr <- make_gr(1, strand)
    alt <- find_moved(gr)
    expect_equal(length(alt), 1L)
    expect_equal(as.integer(GenomicRanges::start(alt)), 11L)
    expect_equal(as.integer(GenomicRanges::end(alt)), 15L)
    expect_equal(alt$tx_id, "split")
    expect_equal(alt$event_tx_id, "fused")
    expect_equal(alt$event_type, moved)
    # 15 and 21 face the intron: not alternative splice sites
    expect_equal(length(find_other(gr)), 0L)
    expect_equal(
      sort(find_all_events(gr, verbose = FALSE)$event_type),
      sort(c("si", moved))
    )

    # fused is up: the same change from the other side
    gr <- make_gr(-1, strand)
    alt <- find_moved(gr)
    expect_equal(length(alt), 1L)
    expect_equal(as.integer(GenomicRanges::start(alt)), 13L)
    expect_equal(as.integer(GenomicRanges::end(alt)), 25L)
    expect_equal(alt$tx_id, "fused")
    expect_equal(alt$event_tx_id, "split")
    expect_equal(alt$event_type, moved)
    expect_equal(length(find_other(gr)), 0L)
    expect_equal(
      sort(find_all_events(gr, verbose = FALSE)$event_type),
      sort(c("ri", moved))
    )
  }
})

# Test for find_a3ss
test_that("find_a3ss test", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_a3ss(gr, n_events = 3)

  result <- find_a3ss(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "a3ss"))
})


# Test for find_a5ss
test_that("find_a5ss test", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_a5ss(gr, n_events = 3)

  result <- find_a5ss(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "a5ss"))
})

# Test that the a5ss/a3ss labels follow the strand
test_that("find_a5ss and find_a3ss respect the minus strand", {
  # the same five exons, but read right to left: exon_rank 1 is the 41-45
  # exon, so the exon end is the acceptor and the exon start is the donor,
  # the opposite of the "+" strand case above. a shifted boundary that
  # would be an a3ss on "+" is therefore an a5ss here.
  base <- data.frame(
    seqnames = "chr1",
    start = c(1, 11, 21, 31, 41),
    end = c(5, 15, 25, 35, 45),
    strand = "-",
    gene_id = 1
  )
  # tx 1 is the anchor, tx 2 carries the shifted exon
  make_gr <- function(alt) {
    dplyr::bind_rows(
      base |> dplyr::mutate(tx_id = 1, estimate = -1, exon_rank = 5:1),
      alt |> dplyr::mutate(tx_id = 2, estimate = 1, exon_rank = 5:1)
    ) |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }

  # the donor moves (21-25 -> 23-25): on "-" that is the exon start
  gr_a5 <- make_gr(base |> dplyr::mutate(start = replace(start, 3, 23)))
  a5ss <- find_a5ss(gr_a5)
  expect_equal(length(a5ss), 1L)
  expect_equal(as.integer(GenomicRanges::start(a5ss)), 23L)
  expect_equal(GenomicRanges::mcols(a5ss)$event_type, "a5ss")
  expect_equal(length(find_a3ss(gr_a5)), 0L)

  # the acceptor moves (21-25 -> 21-23): on "-" that is the exon end
  gr_a3 <- make_gr(base |> dplyr::mutate(end = replace(end, 3, 23)))
  a3ss <- find_a3ss(gr_a3)
  expect_equal(length(a3ss), 1L)
  expect_equal(as.integer(GenomicRanges::end(a3ss)), 23L)
  expect_equal(GenomicRanges::mcols(a3ss)$event_type, "a3ss")
  expect_equal(length(find_a5ss(gr_a3)), 0L)
})

# Test that the first / last exon rule applies to both exons of a pair
test_that("a partner's first or last exon gives no a3ss or a5ss", {
  # `exons` is a list of c(start, end) in genomic order; ranks follow
  # transcription, so they are reversed on "-"
  make_tx <- function(exons, tx_id, estimate, strand) {
    n <- length(exons)
    data.frame(
      seqnames = "chr1",
      start = vapply(exons, function(e) e[1], numeric(1)),
      end = vapply(exons, function(e) e[2], numeric(1)),
      strand = strand,
      gene_id = "g1",
      tx_id = tx_id,
      exon_rank = if (strand == "-") rev(seq_len(n)) else seq_len(n),
      estimate = estimate
    )
  }
  # `sign` = 1 keeps the terminal exon in the down transcript, -1 swaps
  # the two so that it sits in the up transcript instead
  make_gr <- function(terminal, internal, strand = "+", sign = 1) {
    dplyr::bind_rows(
      make_tx(terminal, "terminal", -1 * sign, strand),
      make_tx(internal, "internal", 1 * sign, strand)
    ) |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }
  types <- function(gr) {
    # as.character() so that two empty results give character(0), not NULL
    as.character(c(find_a5ss(gr)$event_type, find_a3ss(gr)$event_type))
  }

  # 15-30 is the first exon of one transcript and overlaps the internal
  # exon 21-30 of the other. the two starts differ, but 15 is where
  # transcription begins, not an acceptor: an atss and nothing else
  first <- list(c(15, 30), c(41, 50))
  inner <- list(c(1, 6), c(21, 30), c(41, 50))
  # 21-36 is the last exon of one transcript and overlaps the internal
  # exon 21-30 of the other. 36 is where transcription ends, not a donor
  last <- list(c(1, 10), c(21, 36))
  inner_last <- list(c(1, 10), c(21, 30), c(41, 50))

  for (sign in c(1, -1)) {
    gr <- make_gr(first, inner, sign = sign)
    expect_equal(types(gr), character(0))
    expect_equal(length(find_atss(gr)), 1L)

    gr <- make_gr(last, inner_last, sign = sign)
    expect_equal(types(gr), character(0))
    expect_equal(length(find_ates(gr)), 1L)
  }

  # on "-" the same coordinates are read right to left: 21-36 is now a
  # first exon whose start is the donor, and 15-30 a last exon
  for (sign in c(1, -1)) {
    gr <- make_gr(last, inner_last, strand = "-", sign = sign)
    expect_equal(types(gr), character(0))
    expect_equal(length(find_atss(gr)), 1L)

    gr <- make_gr(first, inner, strand = "-", sign = sign)
    expect_equal(types(gr), character(0))
    expect_equal(length(find_ates(gr)), 1L)
  }

  # the other boundary of a first / last exon is a real splice site, so
  # it is still compared. first exon 15-30 against 21-34: the donor moved
  # (a5ss), the start is still not an acceptor (no a3ss)
  for (sign in c(1, -1)) {
    gr <- make_gr(first, list(c(1, 6), c(21, 34), c(41, 50)), sign = sign)
    expect_equal(types(gr), "a5ss")
    # last exon 21-36 against 17-30: the acceptor moved, 36 is no donor
    gr <- make_gr(last, list(c(1, 10), c(17, 30), c(41, 50)), sign = sign)
    expect_equal(types(gr), "a3ss")
  }
})

# Test that an overlapping gene cannot hide an alternative splice site
test_that("find_a5ss and find_a3ss compare exons within the same gene", {
  # gene A has a real a5ss: posA moves the donor of the 21-25 exon to 23.
  # gene B is a readthrough over A whose negative transcript reuses the
  # shifted 21-23 exon exactly. the identity check must stay within each
  # gene, or the 21-23 candidate is dropped as "shared" with gene B.
  gene_a <- data.frame(
    start = c(1, 11, 21, 31, 41),
    end = c(5, 15, 25, 35, 45),
    exon_rank = 1:5,
    gene_id = "A"
  )
  gr <- dplyr::bind_rows(
    gene_a |> dplyr::mutate(tx_id = "negA", estimate = -1),
    gene_a |>
      dplyr::mutate(
        tx_id = "posA",
        estimate = 1,
        end = replace(end, 3, 23)
      ),
    data.frame(
      start = c(21, 31, 51, 61),
      end = c(23, 35, 55, 65),
      exon_rank = 1:4,
      gene_id = "B",
      tx_id = "negB",
      estimate = -1
    )
  ) |>
    dplyr::mutate(seqnames = "chr1", strand = "+") |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")


  a5ss <- find_a5ss(gr)
  expect_equal(length(a5ss), 1L)
  expect_equal(as.integer(GenomicRanges::start(a5ss)), 21L)
  expect_equal(as.integer(GenomicRanges::end(a5ss)), 23L)
  expect_equal(as.character(a5ss$tx_id), "posA")
  expect_equal(as.character(a5ss$event_tx_id), "negA")
  expect_equal(length(find_a3ss(gr)), 0L)
})

# Test for find_atss
test_that("find_atss test", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_atss(gr, n_events = 3)

  result <- find_atss(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "atss"))
})

# Test for find_ates
test_that("find_ates test", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_ates(gr, n_events = 3)

  result <- find_ates(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "ates"))
})

# Test the non-overlapping variant: the terminal exon is dropped, so the
# next exon along becomes terminal and does not overlap its partner
test_that("find_atss and find_ates detect mode = 'drop' events", {
  gr <- create_mock_data(3, 3, 6)
  gr <- generate_atss(gr, n_events = 3, mode = "drop")
  expect_true(any(find_atss(gr)$event_type == "atss"))

  gr <- create_mock_data(3, 3, 6)
  gr <- generate_ates(gr, n_events = 3, mode = "drop")
  expect_true(any(find_ates(gr)$event_type == "ates"))
})

# Test that the two are not confused with each other
test_that("a moved start is not reported as a moved end", {
  gr <- create_mock_data(3, 3, 6)
  gr <- generate_atss(gr, n_events = 3)
  expect_gt(length(find_atss(gr)), 0L)
  expect_equal(length(find_ates(gr)), 0L)

  gr <- create_mock_data(3, 3, 6)
  gr <- generate_ates(gr, n_events = 3)
  expect_gt(length(find_ates(gr)), 0L)
  expect_equal(length(find_atss(gr)), 0L)
})

# Test that the labels follow the strand: on "-" the first exon by rank
# is the rightmost one, so its transcription start is its genomic end
test_that("find_atss and find_ates work on the minus strand", {
  gr <- create_mock_data(3, 3, 6, strand = "-")
  gr <- generate_atss(gr, n_events = 3)
  expect_true(any(find_atss(gr)$event_type == "atss"))
  expect_equal(length(find_ates(gr)), 0L)

  gr <- create_mock_data(3, 3, 6, strand = "-")
  gr <- generate_ates(gr, n_events = 3)
  expect_true(any(find_ates(gr)$event_type == "ates"))
  expect_equal(length(find_atss(gr)), 0L)
})

# Test for find_se with new mock data
test_that("find_se test with generate_se", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_se(gr, n_events = 1)

  result <- find_se(gr)

  expect_s4_class(result, "GRanges")
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true(any(result$event_type == "se"))
})

# Test for find_all_events
test_that("find_all_events returns combined GRanges with multiple event types", {
  gr <- create_mock_data(3, 3, 6)
  gr <- preprocess(gr, coef_col = "estimate")
  gr <- generate_se(gr, n_events = 1)
  gr <- generate_a3ss(gr, n_events = 1)
  gr <- generate_a5ss(gr, n_events = 1)

  result <- find_all_events(gr, type = "over", verbose = FALSE)

  expect_s4_class(result, "GRanges")
  expect_true(length(result) > 0L)
  expect_true("event_type" %in% names(GenomicRanges::mcols(result)))
  expect_true("se" %in% result$event_type)
})

test_that("find_all_events returns empty GRanges when no events exist", {
  gr <- no_event_mock_data()
  gr <- preprocess(gr, coef_col = "estimate")

  result <- find_all_events(gr, verbose = FALSE)

  expect_s4_class(result, "GRanges")
  expect_equal(length(result), 0L)
})

# Test every finder against a minus-strand fixture
test_that("all find_* functions work on minus-strand data", {
  # seven "-" strand genes, one engineered event each. exon_rank runs right
  # to left, so this checks that the finders key off exon_rank and strand
  # rather than off genomic order.
  gr <- preprocess(minus_strand_mock_data(), coef_col = "estimate")

  # g1: pos1 splices out 21-25, which is exon_rank 3 of neg1
  se <- find_se(gr)
  expect_s4_class(se, "GRanges")
  expect_equal(length(se), 1L)
  expect_equal(GenomicRanges::start(se), 21L)
  expect_equal(GenomicRanges::end(se), 25L)
  expect_equal(as.character(GenomicRanges::strand(se)), "-")
  expect_equal(se$tx_id, "neg1")
  expect_equal(se$exon_rank, 3L)
  expect_equal(se$event_tx_id, "pos1")
  expect_equal(se$event_type, "se")

  # g6: the roles are reversed, so 521-525 is present only in pos6
  ie <- find_ie(gr)
  expect_s4_class(ie, "GRanges")
  expect_equal(length(ie), 1L)
  expect_equal(GenomicRanges::start(ie), 521L)
  expect_equal(GenomicRanges::end(ie), 525L)
  expect_equal(ie$tx_id, "pos6")
  expect_equal(ie$event_tx_id, "neg6")
  expect_equal(ie$event_type, "ie")

  # g2: 121-125 (neg2) and 131-135 (pos2) sit between the same flanks and
  # are disjoint. results are interleaved candidate-then-partner.
  mxe <- find_mxe(gr)
  expect_s4_class(mxe, "GRanges")
  expect_equal(length(mxe), 2L)
  expect_equal(GenomicRanges::start(mxe), c(121L, 131L))
  expect_equal(GenomicRanges::end(mxe), c(125L, 135L))
  expect_equal(mxe$tx_id, c("neg2", "pos2"))
  expect_equal(mxe$event_tx_id, c("pos2", "neg2"))
  expect_equal(mxe$event_type, rep("mxe", 2L))

  # g3: pos3 retains the 216-220 intron of neg3
  ri <- find_ri(gr)
  expect_s4_class(ri, "GRanges")
  expect_equal(length(ri), 1L)
  expect_equal(GenomicRanges::start(ri), 211L)
  expect_equal(GenomicRanges::end(ri), 225L)
  expect_equal(ri$tx_id, "pos3")
  expect_equal(ri$event_tx_id, "neg3")
  expect_equal(ri$event_type, "ri")

  # g7: the roles are reversed, so neg7 retains the 616-620 intron of pos7
  si <- find_si(gr)
  expect_s4_class(si, "GRanges")
  expect_equal(length(si), 1L)
  expect_equal(GenomicRanges::start(si), 611L)
  expect_equal(GenomicRanges::end(si), 625L)
  expect_equal(si$tx_id, "neg7")
  expect_equal(si$event_tx_id, "pos7")
  expect_equal(si$event_type, "si")

  # g4: the exon start moves (311-315 -> 313-315). on "-" the start is the
  # donor, so this is an a5ss and must not be reported as an a3ss.
  a5ss <- find_a5ss(gr)
  expect_s4_class(a5ss, "GRanges")
  expect_equal(length(a5ss), 1L)
  expect_equal(GenomicRanges::start(a5ss), 313L)
  expect_equal(GenomicRanges::end(a5ss), 315L)
  expect_equal(a5ss$tx_id, "pos4")
  expect_equal(a5ss$event_tx_id, "neg4")
  expect_equal(a5ss$event_type, "a5ss")

  # g5: the exon end moves (411-415 -> 411-413), the acceptor on "-"
  a3ss <- find_a3ss(gr)
  expect_s4_class(a3ss, "GRanges")
  expect_equal(length(a3ss), 1L)
  expect_equal(GenomicRanges::start(a3ss), 411L)
  expect_equal(GenomicRanges::end(a3ss), 413L)
  expect_equal(a3ss$tx_id, "pos5")
  expect_equal(a3ss$event_tx_id, "neg5")
  expect_equal(a3ss$event_type, "a3ss")

  # the flank lookup labels the rank k - 1 exon "left", which on "-" is
  # genomically the right-hand one. "over" and "identical" are symmetric
  # and the filters are on abs(l - r); "boundary" compares the inner boundary,
  # which on "-" is the start of the left flank and the end of the right
  # one. all three types must agree.
  counts <- vapply(
    c("boundary", "over", "identical"),
    function(ty) {
      c(
        se = length(find_se(gr, type = ty)),
        ie = length(find_ie(gr, type = ty)),
        mxe = length(find_mxe(gr, type = ty))
      )
    },
    integer(3L)
  )
  expect_equal(
    counts,
    cbind(
      boundary = c(se = 1L, ie = 1L, mxe = 2L),
      over = c(se = 1L, ie = 1L, mxe = 2L),
      "identical" = c(se = 1L, ie = 1L, mxe = 2L)
    )
  )

  # and the wrapper picks up all seven types, with nothing extra
  all_events <- find_all_events(gr, verbose = FALSE)
  expect_s4_class(all_events, "GRanges")
  expect_equal(length(all_events), 8L)
  expect_equal(
    sort(unique(all_events$event_type)),
    c("a3ss", "a5ss", "ie", "mxe", "ri", "se", "si")
  )
  expect_true(all(as.character(GenomicRanges::strand(all_events)) == "-"))
})

test_that("find_se counts isoforms, not exons, when picking candidates", {
  gr <- preprocess(intron_split_mock_data(), coef_col = "estimate")

  result <- find_se(gr, type = "boundary")

  expect_s4_class(result, "GRanges")
  # exactly one event: the 100-300 exon of neg1, skipped by posC
  expect_equal(length(result), 1L)
  expect_equal(GenomicRanges::start(result), 100L)
  expect_equal(GenomicRanges::end(result), 300L)
  expect_equal(as.character(result$tx_id), "neg1")
  expect_equal(as.character(result$event_type), "se")
  # posA and posB keep the region (split in two), only posC skips it
  expect_equal(as.character(result$event_tx_id), "posC")
})

test_that("type = 'boundary' matches the flank's inner boundary", {
  # down skips nothing; its 21-30 exon is the candidate. up_inner shares
  # the boundaries facing the candidate (10 and 41) but not the outer ones,
  # up_outer the reverse. only up_inner is a boundary match, on both
  # strands: on "-" the rank k - 1 flank is 41-50 and its inner boundary
  # is its start, so ignoring the strand would pick up_outer instead
  make_gr <- function(tx_strand) {
    dplyr::bind_rows(
      data.frame(
        start = c(1, 21, 41), end = c(10, 30, 50),
        tx_id = "down", estimate = -1
      ),
      data.frame(
        start = c(3, 41), end = c(10, 48), tx_id = "up_inner", estimate = 1
      ),
      data.frame(
        start = c(1, 39), end = c(12, 50), tx_id = "up_outer", estimate = 1
      )
    ) |>
      dplyr::mutate(seqnames = "chr1", strand = tx_strand, gene_id = "g1") |>
      dplyr::group_by(tx_id) |>
      # exon_rank follows transcription: rank 1 is the rightmost on "-"
      dplyr::arrange(
        if (tx_strand == "-") -start else start,
        .by_group = TRUE
      ) |>
      dplyr::mutate(exon_rank = dplyr::row_number()) |>
      dplyr::ungroup() |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }

  for (tx_strand in c("+", "-")) {
    gr <- make_gr(tx_strand)

    boundary <- find_se(gr, type = "boundary")
    expect_equal(length(boundary), 1L)
    expect_equal(as.integer(GenomicRanges::start(boundary)), 21L)
    expect_equal(boundary$event_tx_id, "up_inner")

    # "over" (the default) takes both, "identical" neither
    expect_equal(sort(find_se(gr)$event_tx_id), c("up_inner", "up_outer"))
    expect_equal(length(find_se(gr, type = "identical")), 0L)
  }
})

test_that("extra arguments are passed on to findOverlaps", {
  # up's first exon (13-15) stops 2 bp short of down's left flank (1-10),
  # so the flank only matches once maxgap covers the gap
  gr <- dplyr::bind_rows(
    data.frame(
      start = c(1, 21, 41), end = c(10, 30, 50), tx_id = "down", estimate = -1
    ),
    data.frame(start = c(13, 41), end = c(15, 50), tx_id = "up", estimate = 1)
  ) |>
    dplyr::mutate(seqnames = "chr1", strand = "+", gene_id = "g1") |>
    dplyr::group_by(tx_id) |>
    dplyr::mutate(exon_rank = dplyr::row_number()) |>
    dplyr::ungroup() |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")

  expect_equal(length(find_se(gr)), 0L)
  se <- find_se(gr, maxgap = 2L)
  expect_equal(length(se), 1L)
  expect_equal(as.integer(GenomicRanges::start(se)), 21L)

  # and through the wrapper
  expect_false("se" %in% find_all_events(gr, verbose = FALSE)$event_type)
  expect_true(
    "se" %in% find_all_events(gr, verbose = FALSE, maxgap = 2L)$event_type
  )
})

test_that("minoverlap is passed on to findOverlaps", {
  # down skips nothing; its 21-30 exon is the candidate. up's first exon
  # (8-10) overlaps down's left flank (1-10) by 3 bp and shares its end,
  # so both "over" and "boundary" match it until minoverlap exceeds 3
  make_gr <- function(up_first) {
    dplyr::bind_rows(
      data.frame(
        start = c(1, 21, 41), end = c(10, 30, 50), tx_id = "down", estimate = -1
      ),
      data.frame(
        start = c(up_first[1], 41), end = c(up_first[2], 50),
        tx_id = "up", estimate = 1
      )
    ) |>
      dplyr::mutate(seqnames = "chr1", strand = "+", gene_id = "g1") |>
      dplyr::group_by(tx_id) |>
      dplyr::mutate(exon_rank = dplyr::row_number()) |>
      dplyr::ungroup() |>
      plyranges::as_granges() |>
      preprocess(coef_col = "estimate")
  }

  # 8-10 overlaps the flank by 3 bp and shares its end
  gr <- make_gr(c(8, 10))
  for (type in c("over", "boundary")) {
    expect_equal(length(find_se(gr, type = type)), 1L, info = type)
    expect_equal(length(find_se(gr, type = type, minoverlap = 3L)), 1L,
      info = type
    )
    expect_equal(length(find_se(gr, type = type, minoverlap = 4L)), 0L,
      info = type
    )
  }

  # inverse and the wrapper honour it too
  expect_equal(length(find_se(gr, minoverlap = 4L, inverse = TRUE)), 0L)
  expect_true("se" %in% find_all_events(gr, verbose = FALSE)$event_type)
  expect_false(
    "se" %in% find_all_events(gr, verbose = FALSE, minoverlap = 4L)$event_type
  )
})

test_that("type = 'identical' needs both flanks to match exactly", {
  # down skips nothing; its 21-30 exon is the candidate. up_same keeps both
  # flanks as they are, up_left is 1 bp longer on the left flank, up_right
  # 1 bp shorter on the right one (only its outer end moves)
  gr <- dplyr::bind_rows(
    data.frame(
      start = c(1, 21, 41), end = c(10, 30, 50), tx_id = "down", estimate = -1
    ),
    data.frame(start = c(1, 41), end = c(10, 50), tx_id = "up_same", estimate = 1),
    data.frame(start = c(1, 41), end = c(11, 50), tx_id = "up_left", estimate = 1),
    data.frame(start = c(1, 41), end = c(10, 49), tx_id = "up_right", estimate = 1)
  ) |>
    dplyr::mutate(seqnames = "chr1", strand = "+", gene_id = "g1") |>
    dplyr::group_by(tx_id) |>
    dplyr::mutate(exon_rank = dplyr::row_number()) |>
    dplyr::ungroup() |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")

  identical <- find_se(gr, type = "identical")
  expect_equal(length(identical), 1L)
  expect_equal(as.integer(GenomicRanges::start(identical)), 21L)
  expect_equal(identical$event_tx_id, "up_same")

  # looser types take the near misses too: up_left's inner boundary (11)
  # moved, so "boundary" drops it, while up_right's (41) is intact
  expect_equal(
    sort(find_se(gr, type = "boundary")$event_tx_id),
    c("up_right", "up_same")
  )
  expect_equal(
    sort(find_se(gr, type = "over")$event_tx_id),
    c("up_left", "up_right", "up_same")
  )
})

# ---- find_cse / find_cie: consecutive skipped / included exons ----

# builds a preprocessed GRanges from a named list of transcripts, each
# list(estimate, exons) with exons as c(start, end) in genomic order. ranks
# follow transcription, so they are reversed on "-"
block_gr <- function(txs, strand = "+", gene_id = "g1") {
  rows <- lapply(names(txs), function(tx) {
    exons <- txs[[tx]][[2]]
    n <- length(exons)
    data.frame(
      seqnames = "chr1",
      start = vapply(exons, function(e) e[1], numeric(1)),
      end = vapply(exons, function(e) e[2], numeric(1)),
      strand = strand,
      gene_id = gene_id,
      tx_id = tx,
      exon_rank = if (strand == "-") rev(seq_len(n)) else seq_len(n),
      estimate = txs[[tx]][[1]]
    )
  })
  dplyr::bind_rows(rows) |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")
}
# "tx:start-end>partner" for every row, sorted
event_keys <- function(res) {
  if (length(res) == 0L) {
    return(character(0))
  }
  sort(paste0(
    res$tx_id, ":", GenomicRanges::start(res), "-", GenomicRanges::end(res),
    ">", res$event_tx_id
  ))
}

test_that("find_cse finds consecutive skipped exons on both strands", {
  two <- list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up = list(1, list(c(1, 10), c(61, 70)))
  )
  three <- list(
    down = list(
      -1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70), c(81, 90))
    ),
    up = list(1, list(c(1, 10), c(81, 90)))
  )
  for (strand in c("+", "-")) {
    gr <- block_gr(two, strand)
    cse <- find_cse(gr)
    expect_equal(event_keys(cse), c("down:21-30>up", "down:41-50>up"))
    expect_equal(unique(cse$event_type), "cse")
    expect_equal(unique(cse$event_estimate), 1)
    # neither exon is skipped on its own, and nothing is included
    expect_equal(length(find_se(gr)), 0L)
    expect_equal(length(find_cie(gr)), 0L)

    expect_equal(
      event_keys(find_cse(block_gr(three, strand))),
      c("down:21-30>up", "down:41-50>up", "down:61-70>up")
    )

    # the same exons read from the other side are included, not skipped
    flipped <- gr |> dplyr::mutate(estimate = -estimate)
    cie <- find_cie(flipped)
    expect_equal(event_keys(cie), c("down:21-30>up", "down:41-50>up"))
    expect_equal(unique(cie$event_type), "cie")
    expect_equal(length(find_cse(flipped)), 0L)
  }
})

test_that("find_cse and find_se split blocks of one from longer blocks", {
  # up_a skips 21-30 and 41-50 together, up_b skips 21-30 alone
  gr <- block_gr(list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up_a = list(1, list(c(1, 10), c(61, 70))),
    up_b = list(1, list(c(1, 10), c(41, 50), c(61, 70)))
  ))
  expect_equal(
    event_keys(find_cse(gr)), c("down:21-30>up_a", "down:41-50>up_a")
  )
  expect_equal(event_keys(find_se(gr)), "down:21-30>up_b")

  # two separate blocks between one pair of transcripts
  gr <- block_gr(list(
    down = list(-1, list(
      c(1, 10), c(21, 30), c(41, 50), c(61, 70), c(81, 90), c(101, 110),
      c(121, 130)
    )),
    up = list(1, list(c(1, 10), c(61, 70), c(121, 130)))
  ))
  expect_equal(
    event_keys(find_cse(gr)),
    c("down:101-110>up", "down:21-30>up", "down:41-50>up", "down:81-90>up")
  )
})

test_that("find_cse needs both flanks and nothing in between", {
  # the run reaches the first exon: an alternative start, not a skip
  gr <- block_gr(list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up = list(1, list(c(41, 50), c(61, 70)))
  ))
  expect_equal(length(find_cse(gr)), 0L)

  # two exons swapped for one: the flanks are not adjacent in up
  gr <- block_gr(list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(81, 90))),
    up = list(1, list(c(1, 10), c(61, 70), c(81, 90)))
  ))
  expect_equal(length(find_cse(gr)), 0L)
  expect_equal(length(find_cie(gr)), 0L)

  # up keeps the middle exon of three: nothing is skipped as a run
  gr <- block_gr(list(
    down = list(
      -1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70), c(81, 90))
    ),
    up = list(1, list(c(1, 10), c(41, 50), c(81, 90)))
  ))
  expect_equal(length(find_cse(gr)), 0L)
  expect_equal(
    event_keys(find_se(gr)), c("down:21-30>up", "down:61-70>up")
  )
})

test_that("find_cse applies the match type to the flanks of the block", {
  # the upstream flank has a moved donor (1-10 against 1-14)
  txs <- list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up = list(1, list(c(1, 14), c(61, 70)))
  )
  for (strand in c("+", "-")) {
    gr <- block_gr(txs, strand)
    expect_equal(length(find_cse(gr, type = "over")), 2L)
    expect_equal(length(find_cse(gr, type = "boundary")), 0L)
    expect_equal(length(find_cse(gr, type = "identical")), 0L)
  }
  # the outer boundary of a flank may differ under "boundary"
  txs$up <- list(1, list(c(3, 10), c(61, 75)))
  for (strand in c("+", "-")) {
    gr <- block_gr(txs, strand)
    expect_equal(length(find_cse(gr, type = "boundary")), 2L)
    expect_equal(length(find_cse(gr, type = "identical")), 0L)
  }
})

test_that("find_cse compares exons within the same gene", {
  gene_a <- list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up = list(1, list(c(1, 10), c(61, 70)))
  )
  # gene B overlaps A. its up transcript covers the skipped block, which
  # must not mask it, and its down transcript has two exons between
  # flanks that only gene A's up transcript matches, which must not be
  # reported against gene A
  gene_b <- list(
    up_b = list(1, list(c(15, 55), c(201, 210))),
    down_b = list(-1, list(c(1, 10), c(22, 29), c(42, 49), c(61, 70)))
  )
  gr <- c(
    block_gr(gene_a, gene_id = "A"), block_gr(gene_b, gene_id = "B")
  ) |>
    preprocess(coef_col = "estimate")
  expect_equal(event_keys(find_cse(gr)), c("down:21-30>up", "down:41-50>up"))
})

test_that("blocks of one exon are exactly what find_se reports", {
  for (seed in seq_len(12)) {
    set.seed(seed)
    gr <- create_mock_data(
      n_genes = 3, n_tx_per_gene = 4, n_exons_per_tx = 6,
      strand = c("+", "-")[seed %% 2 + 1]
    ) |>
      generate_se(n_events = 2) |>
      generate_a5ss(n_events = 1) |>
      generate_ri(n_events = 1)
    for (type in c("over", "boundary", "identical")) {
      for (inverse in c(FALSE, TRUE)) {
        blocks <- find_skip_blocks(gr, type, if (inverse) -1 else 1)
        # keys built inside mutate(), which recycles to zero rows; a bare
        # paste0() of empty columns would return one ":->" string
        single <- blocks |>
          dplyr::filter(n_block == 1) |>
          dplyr::mutate(
            block_key = paste0(tx_id, ":", start, "-", end, ">", event_tx_id)
          )
        expect_equal(
          sort(single$block_key),
          event_keys(find_se(gr, type, inverse = inverse))
        )
      }
    }
  }
})

test_that("find_all_events includes cse and cie", {
  gr <- block_gr(list(
    down = list(-1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70))),
    up = list(1, list(c(1, 10), c(61, 70)))
  ))
  expect_equal(
    find_all_events(gr, verbose = FALSE)$event_type, c("cse", "cse")
  )
  # up includes the two exons that down splices past
  gr <- block_gr(list(
    down = list(-1, list(c(1, 10), c(61, 70))),
    up = list(1, list(c(1, 10), c(21, 30), c(41, 50), c(61, 70)))
  ))
  expect_equal(
    find_all_events(gr, verbose = FALSE)$event_type, c("cie", "cie")
  )
})

# ---- generators: each finder recovers what its generator simulates ----

# exons as "tx:start-end", sorted and unique: a finder reports an exon once
# per partner transcript, sim_event marks it once
exon_keys <- function(gr) {
  sort(unique(paste0(
    gr$tx_id, ":", GenomicRanges::start(gr), "-", GenomicRanges::end(gr)
  )))
}

test_that("each finder reports exactly the exons its generator simulates", {
  # generator and finder per event type. ie, cie and si have generators of
  # their own, which edit a down transcript, so none of these needs the
  # signs flipped. atss / ates run in both modes: "drop" is a separate
  # code path in generate_alt_ts(), and the case an overlap could not
  # reach. mxe has its own test below: the isoforms it leaves untouched
  # are an se / ie against the edited pair, so the last check would fail.
  drop_mode <- function(generate) {
    function(gr, n_events) generate(gr, n_events, mode = "drop")
  }
  pairs <- list(
    se = list(generate_se, find_se),
    ie = list(generate_ie, find_ie),
    cse = list(generate_cse, find_cse),
    cie = list(generate_cie, find_cie),
    ri = list(generate_ri, find_ri),
    si = list(generate_si, find_si),
    a5ss = list(generate_a5ss, find_a5ss),
    a3ss = list(generate_a3ss, find_a3ss),
    atss = list(generate_atss, find_atss),
    ates = list(generate_ates, find_ates),
    atss_drop = list(drop_mode(generate_atss), find_atss),
    ates_drop = list(drop_mode(generate_ates), find_ates)
  )
  # one seed per strand: the test runs every pair on both strands, and
  # more seeds only drew other random genes at a large cost in runtime
  for (st in c("+", "-")) {
    set.seed(1)
    gr <- create_mock_data(
      n_genes = 3, n_tx_per_gene = 4, n_exons_per_tx = 7, strand = st
    )
    for (ev in names(pairs)) {
      info <- paste(ev, st)
      sim <- pairs[[ev]][[1]](gr, n_events = 2)
      found <- pairs[[ev]][[2]](sim)
      expect_gt(length(found), 0L, label = info)
      expect_equal(
        exon_keys(found), exon_keys(sim[sim$sim_event]), info = info
      )
      # the generator makes this event and no other
      expect_equal(
        unique(find_all_events(sim, verbose = FALSE)$event_type),
        sub("_drop$", "", ev),
        info = info
      )
    }
  }
})

test_that("generate_mxe marks the edited pair only, one pair per gene", {
  # sim_event used to be set by coordinates, so every isoform sharing the
  # two exons was marked, and two events could land in one gene. those
  # other isoforms are an se / ie against the pair, so unlike the test
  # above this does not check find_all_events() for other types
  for (st in c("+", "-")) {
    for (seed in 1:3) {
      set.seed(seed)
      gr <- create_mock_data(
        n_genes = 3, n_tx_per_gene = 4, n_exons_per_tx = 7, strand = st
      )
      info <- paste("mxe", st, "seed", seed)
      sim <- generate_mxe(gr, n_events = 2)
      marked <- sim[sim$sim_event]
      # one down and one up exon per event, in two different genes
      expect_equal(length(marked), 4L, info = info)
      expect_equal(length(unique(marked$gene_id)), 2L, info = info)
      expect_equal(
        sort(sign(marked$estimate)), c(-1, -1, 1, 1), info = info
      )
      expect_equal(exon_keys(find_mxe(sim)), exon_keys(marked), info = info)
    }
  }
})

test_that("a run of n_skip exons is a cse, never an se", {
  set.seed(4)
  gr <- create_mock_data(n_genes = 3, n_tx_per_gene = 2, n_exons_per_tx = 7)
  for (n_skip in 2:4) {
    cse <- generate_cse(gr, n_events = 3, n_skip = n_skip)
    found <- find_cse(cse)
    # one row per exon of the run, one run per gene
    expect_equal(length(found), 3L * n_skip)
    expect_equal(length(find_se(cse)), 0L)

    cie <- generate_cie(gr, n_events = 3, n_skip = n_skip)
    expect_equal(length(find_cie(cie)), 3L * n_skip)
    expect_equal(length(find_ie(cie)), 0L)
  }
  # and a single skipped exon is an se, never a cse
  expect_equal(length(find_cse(generate_se(gr, n_events = 3))), 0L)
  expect_equal(length(find_cie(generate_ie(gr, n_events = 3))), 0L)
})

# ---- a5ss / a3ss: exons shared with a down isoform ----

test_that("an exon shared with one down isoform still pairs with the others", {
  # up's 21-35 is identical to an exon of down_b, and differs from the
  # 21-30 of down_a by its right-hand boundary
  txs <- list(
    down_a = list(-1, list(c(1, 10), c(21, 30), c(41, 50))),
    down_b = list(-1, list(c(1, 10), c(21, 35), c(41, 50))),
    up = list(1, list(c(1, 10), c(21, 35), c(41, 50)))
  )
  gr <- block_gr(txs)
  expect_equal(event_keys(find_a5ss(gr)), "up:21-35>down_a")
  expect_equal(length(find_a3ss(gr)), 0L)
  # on "-" the right-hand boundary is the acceptor
  gr_minus <- block_gr(txs, "-")
  expect_equal(event_keys(find_a3ss(gr_minus)), "up:21-35>down_a")
  expect_equal(length(find_a5ss(gr_minus)), 0L)

  # the same transcripts with up and down exchanged give the same pair,
  # reported from the other side. down_b is identical to up there and
  # gives nothing
  flipped <- gr |> dplyr::mutate(estimate = -estimate)
  expect_equal(event_keys(find_a5ss(flipped)), "down_a:21-30>up")
  expect_equal(length(find_a3ss(flipped)), 0L)
})

test_that("a5ss and a3ss do not depend on which transcript is up", {
  # "type tx-tx" with the pair unordered, so both directions compare equal
  pair_keys <- function(gr) {
    keys <- lapply(list(find_a5ss(gr), find_a3ss(gr)), function(res) {
      if (length(res) == 0L) {
        return(character(0))
      }
      tx <- as.character(res$tx_id)
      partner <- as.character(res$event_tx_id)
      paste(res$event_type, pmin(tx, partner), pmax(tx, partner))
    })
    sort(unique(unlist(keys)))
  }
  n_pairs <- 0L
  for (seed in seq_len(10)) {
    set.seed(seed)
    gr <- create_mock_data(
      n_genes = 3, n_tx_per_gene = 5, n_exons_per_tx = 6,
      strand = c("+", "-")[seed %% 2 + 1]
    ) |>
      generate_a5ss(n_events = 2) |>
      generate_a3ss(n_events = 2) |>
      generate_ri(n_events = 1) |>
      generate_atss(n_events = 1)
    flipped <- gr |> dplyr::mutate(estimate = -estimate)
    expect_equal(pair_keys(gr), pair_keys(flipped))
    n_pairs <- n_pairs + length(pair_keys(gr))
  }
  # the comparison above is not vacuous
  expect_gt(n_pairs, 0L)
})

test_that("add_tx_pair labels events by unordered transcript pair", {
  gr <- data.frame(
    seqnames = "chr1",
    start = c(1, 101, 201, 1, 201),
    end = c(50, 150, 250, 50, 250),
    strand = "+",
    gene_id = "g1",
    tx_id = c("b", "b", "b", "a", "a"),
    exon_rank = c(1, 2, 3, 1, 2),
    estimate = c(-1, -1, -1, 1, 1)
  ) |>
    plyranges::as_granges() |>
    preprocess(coef_col = "estimate")
  events <- find_all_events(gr, verbose = FALSE)

  out <- add_tx_pair(events)
  expect_true(all(out$tx_pair == "a-b"))
  expect_equal(length(out), length(events))
  expect_equal(add_tx_pair(events, sep = "_")$tx_pair[1], "a_b")

  # swapping the two transcripts gives the same label
  swapped <- events
  swapped$tx_id <- events$event_tx_id
  swapped$event_tx_id <- events$tx_id
  expect_equal(add_tx_pair(swapped)$tx_pair, out$tx_pair)

  # empty input passes through with an empty column
  empty <- add_tx_pair(GenomicRanges::GRanges())
  expect_equal(empty$tx_pair, character(0))

  expect_error(add_tx_pair(data.frame()), "GRanges")
  expect_error(add_tx_pair(events, sep = c("-", "_")), "single string")
  bad <- events
  bad$event_tx_id <- NULL
  expect_error(add_tx_pair(bad), "event_tx_id")
})
