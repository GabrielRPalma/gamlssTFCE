# Interactive HTML dashboard builder for plot_gamlss_topoplot(interactive =
# TRUE). Zero new package dependencies: the small hand-rolled JSON
# serializer below is all that is needed to embed the plot's simple data
# shapes (named numeric/character/logical vectors, NA, and one level of
# nesting for per-electrode records) directly into the page. All functions
# here are internal (@noRd); the static skeleton/CSS/JS text they assemble
# lives in R/topoplot_html_assets.R.

# ---- Hand-rolled JSON serializer --------------------------------------

#' One JSON scalar from an R atomic value (internal)
#'
#' `NA` of any type (and `NaN`/`Inf`/`-Inf`) become `null`, not JS's native
#' `NaN`/`Infinity`, so every JS consumer can do one `== null` check instead
#' of also needing `Number.isFinite()` checks everywhere.
#'
#' @param v A length-1 atomic value (or `NULL`).
#' @return A character scalar of JSON text.
#' @keywords internal
#' @noRd
json_atom <- function(v) {
  if (is.null(v)) return("null")
  if (length(v) == 1 && is.na(v)) return("null")
  if (is.logical(v)) return(if (isTRUE(v)) "true" else "false")
  if (is.numeric(v)) {
    if (!is.finite(v)) return("null")
    return(sprintf("%.15g", v))
  }
  if (is.character(v)) return(json_string_atom(v))
  # Factors and anything else atomic: fall back to its character form.
  json_string_atom(as.character(v))
}

#' One escaped JSON string, quoted (internal)
#'
#' Standard JSON string escaping, plus replacing every `</` with `<\/`
#' (required because the JSON text this feeds is spliced directly into a
#' `<script>` element - an electrode label or formula string containing the
#' literal substring `</script` would otherwise truncate the page).
#'
#' @param s A length-1 character value (`NA` allowed).
#' @return A character scalar: a double-quoted, escaped JSON string.
#' @keywords internal
#' @noRd
json_string_atom <- function(s) {
  if (is.na(s)) return("null")
  s <- as.character(s)
  if (!nzchar(s)) return("\"\"")

  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  out <- vapply(chars, function(ch) {
    if (identical(ch, "\\")) return("\\\\")
    if (identical(ch, "\"")) return("\\\"")
    if (identical(ch, "\n")) return("\\n")
    if (identical(ch, "\r")) return("\\r")
    if (identical(ch, "\t")) return("\\t")
    code <- utf8ToInt(ch)
    if (!is.na(code) && code < 0x20) return(sprintf("\\u%04x", code))
    ch
  }, character(1), USE.NAMES = FALSE)

  escaped <- paste(out, collapse = "")
  escaped <- gsub("</", "<\\/", escaped, fixed = TRUE)
  paste0("\"", escaped, "\"")
}

#' Serialize an R value to JSON text (internal)
#'
#' Handles every shape the interactive dashboard payload needs: `NULL`,
#' named lists (-> objects, recursing per element so nested per-electrode
#' records fall out for free), unnamed lists (-> arrays), scalars, and named
#' or unnamed atomic vectors (-> objects or arrays respectively). The
#' output is valid JSON, which is also valid JavaScript literal syntax, so
#' callers can splice it straight into a `const x = <output>;` statement -
#' no `JSON.parse()` step needed.
#'
#' @param x An R value: `NULL`, a list, or an atomic vector.
#' @return A character scalar of JSON text.
#' @keywords internal
#' @noRd
to_json <- function(x) {
  if (is.null(x)) return("null")

  if (is.list(x)) {
    n <- length(x)
    if (n == 0) return("[]")
    nms <- names(x)
    if (!is.null(nms) && all(nzchar(nms))) {
      pairs <- vapply(seq_len(n), function(i) {
        paste0(json_string_atom(nms[i]), ":", to_json(x[[i]]))
      }, character(1))
      return(paste0("{", paste(pairs, collapse = ","), "}"))
    }
    return(paste0("[", paste(vapply(x, to_json, character(1)),
                             collapse = ","), "]"))
  }

  # Atomic vector.
  if (length(x) == 0) return("[]")
  if (length(x) == 1 && is.null(names(x))) return(json_atom(x[[1]]))
  nms <- names(x)
  if (!is.null(nms) && all(nzchar(nms))) {
    pairs <- vapply(seq_along(x), function(i) {
      paste0(json_string_atom(nms[i]), ":", json_atom(x[[i]]))
    }, character(1))
    return(paste0("{", paste(pairs, collapse = ","), "}"))
  }
  paste0("[", paste(vapply(x, json_atom, character(1)), collapse = ","), "]")
}

# ---- HTML text escaping -------------------------------------------------

#' Escape text for use in HTML document body content (internal)
#'
#' For text landing in the raw HTML body (title, eyebrow line) - distinct
#' from `json_string_atom()`, which escapes text landing inside the
#' `<script>` block. Using the wrong one for user-supplied text (e.g.
#' skipping this on a title containing `<` or `&`) would produce broken or
#' truncated HTML.
#'
#' @param x Character scalar (or `NULL`, returned as `""`).
#' @return A character scalar with `& < > " '` entity-escaped.
#' @keywords internal
#' @noRd
html_escape_text <- function(x) {
  if (is.null(x)) return("")
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

# ---- Dashboard content builders -----------------------------------------

#' Small "eyebrow" meta line for the dashboard header (internal)
#'
#' Built from whichever of `tfce`/`raw`'s `response`/`formula_rhs`/`effect`
#' fields are present (`tfce` preferred when both carry the same field).
#'
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#' @return A character scalar, or `NULL` if none of those fields are present
#'   on either object.
#' @keywords internal
#' @noRd
gamlss_topoplot_eyebrow <- function(tfce, raw) {
  first_non_null <- function(...) {
    for (v in list(...)) if (!is.null(v)) return(v)
    NULL
  }
  resp <- first_non_null(tfce$response, raw$response)
  rhs  <- first_non_null(tfce$formula_rhs, raw$formula_rhs)
  eff  <- first_non_null(tfce$effect, raw$effect)

  parts <- character(0)
  if (!is.null(resp) && !is.null(rhs)) {
    parts <- c(parts, paste(resp, "~", rhs))
  } else if (!is.null(resp)) {
    parts <- c(parts, resp)
  } else if (!is.null(rhs)) {
    parts <- c(parts, rhs)
  }
  if (!is.null(eff)) {
    parts <- c(parts, paste("effect:", paste(eff, collapse = " x ")))
  }
  if (length(parts) == 0) return(NULL)
  paste(parts, collapse = "   |   ")
}

#' Per-electrode JSON-ready records for the interactive dashboard (internal)
#'
#' Builds one record per electrode with every available feature value (for
#' the client-side color field), the fixed raw/TFCE significance markers,
#' and the full per-electrode tooltip content (raw, TFCE and GAMLSS-fit
#' groups, each `NULL` - rendered as "not computed" - when its source object
#' is absent). All per-electrode alignment goes through the existing
#' `align_to_layout()` helper, so electrode-ID matching/coercion errors are
#' identical to the static plotting path; `family_per_electrode` goes
#' through [get_family_for_electrode()] instead, since it may legitimately
#' be a single string applying to every electrode rather than a named
#' vector.
#'
#' @param layout Layout data frame from [topoplot_layout()].
#' @param feats Feature-definition list from
#'   `gamlss_topoplot_feature_defs()`.
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#'
#' @return An unnamed list of one named list per electrode: `id`, `label`,
#'   `x`, `y`, `values` (named list, one entry per feature key in `feats`),
#'   `filled`, `ringed` (logicals) and `tooltip` (a list with `raw`, `tfce`
#'   and `fit`, each `NULL` or a small named list).
#'
#' @keywords internal
#' @noRd
build_gamlss_topoplot_electrodes <- function(layout, feats, tfce, raw) {
  n <- nrow(layout)
  align <- function(v, what) if (is.null(v)) NULL else align_to_layout(v, layout, what)

  feat_aligned <- stats::setNames(
    lapply(feats, function(f) {
      src <- if (identical(f$source, "raw")) raw else tfce
      align(src[[f$key]], f$key)
    }),
    vapply(feats, `[[`, character(1), "key"))

  raw_lrt <- if (!is.null(raw)) align(raw$LRT, "LRT") else NULL
  raw_df  <- if (!is.null(raw)) align(raw$df, "df") else NULL
  raw_p   <- if (!is.null(raw)) align(raw$raw_pvalues, "raw_pvalues") else NULL
  raw_sig <- if (!is.null(raw)) align(raw$raw_significant, "raw_significant") else NULL

  tfce_score <- if (!is.null(tfce)) align(tfce$observed_tfce, "observed_tfce") else NULL
  tfce_p     <- if (!is.null(tfce)) align(tfce$pvalues, "pvalues") else NULL
  tfce_sig   <- if (!is.null(tfce)) align(tfce$significant, "significant") else NULL

  # The fit diagnostics are routinely split across the two objects: the
  # recommended workflow runs family selection once (populating gaics /
  # wp_out_percentage / tail_residual on that result) and passes the winning
  # family_per_electrode into the other call (which then carries the family
  # but NULL diagnostics). So each piece is sourced from whichever object
  # actually has it, tfce preferred when both do (deterministic, not
  # reconciled).
  pick_fit_field <- function(field) {
    if (!is.null(tfce) && !is.null(tfce[[field]])) return(tfce[[field]])
    if (!is.null(raw) && !is.null(raw[[field]])) return(raw[[field]])
    NULL
  }
  fam_map  <- pick_fit_field("family_per_electrode")
  fit_gaic <- align(pick_fit_field("gaics"), "gaics")
  fit_wp   <- align(pick_fit_field("wp_out_percentage"), "wp_out_percentage")
  fit_tail <- align(pick_fit_field("tail_residual"), "tail_residual")
  has_fit  <- !is.null(fam_map) || !is.null(fit_gaic) ||
    !is.null(fit_wp) || !is.null(fit_tail)

  lapply(seq_len(n), function(i) {
    elec_id <- layout$electrode[i]

    values <- stats::setNames(
      lapply(feat_aligned, function(v) unname(v[i])),
      names(feat_aligned))

    tooltip_raw <- if (!is.null(raw)) {
      list(lrt = unname(raw_lrt[i]), df = unname(raw_df[i]),
          p = unname(raw_p[i]), significant = unname(raw_sig[i]))
    } else {
      NULL
    }

    tooltip_tfce <- if (!is.null(tfce)) {
      list(tfceScore = unname(tfce_score[i]), p = unname(tfce_p[i]),
          significant = unname(tfce_sig[i]))
    } else {
      NULL
    }

    tooltip_fit <- if (has_fit) {
      fam <- if (!is.null(fam_map)) {
        get_family_for_electrode(elec_id, fam_map)
      } else {
        NA_character_
      }
      list(family = fam, familyLabel = family_label(fam),
          gaic = unname(fit_gaic[i]), wpOut = unname(fit_wp[i]),
          tailResidual = unname(fit_tail[i]))
    } else {
      NULL
    }

    list(
      id     = elec_id,
      label  = layout$label[i],
      x      = layout$x[i],
      y      = layout$y[i],
      values = values,
      filled = if (!is.null(raw)) isTRUE(raw_sig[i]) else FALSE,
      ringed = if (!is.null(tfce)) isTRUE(tfce_sig[i]) else FALSE,
      tooltip = list(raw = tooltip_raw, tfce = tooltip_tfce, fit = tooltip_fit)
    )
  })
}

#' Build the self-contained interactive dashboard HTML (internal)
#'
#' Substitute the shared pieces into a dashboard skeleton (internal)
#'
#' The one place both dashboard builders assemble their final document.
#' Substitution is `fixed = TRUE` `gsub()` - required, not cosmetic: with
#' `fixed = TRUE` both pattern and replacement are taken 100% literally, so
#' nothing in the replacement text (JSON backslash-escapes, CSS selector
#' regex metacharacters) gets reinterpreted. This is also why placeholder
#' substitution is used instead of `sprintf()`: the CSS is full of literal
#' `%` characters (`width: 100%`) that would collide with `sprintf()`'s
#' escaping.
#'
#' @param skeleton The page skeleton (`.topoplot_html_skeleton` or
#'   `.topoplot_html_multi_skeleton`).
#' @param title,eyebrow Header text (HTML-escaped here; `eyebrow` may be
#'   `NULL`).
#' @param js The page's complete script text (TopoCore + the page app).
#' @param payload_json The `to_json()`-serialized data payload.
#'
#' @return A character scalar: the complete HTML document text.
#'
#' @keywords internal
#' @noRd
render_topoplot_skeleton <- function(skeleton, title, eyebrow, js,
                                     payload_json) {
  html <- skeleton
  html <- gsub("___GAMLSSTFCE_PAGE_TITLE___", html_escape_text(title),
              html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_TITLE_HTML___", html_escape_text(title),
              html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_EYEBROW_HTML___",
              if (is.null(eyebrow)) "" else html_escape_text(eyebrow),
              html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_THEME_CSS___", .topoplot_html_css,
              html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_DASHBOARD_JS___", js, html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_TOPO_DATA_JSON___", payload_json,
              html, fixed = TRUE)
  html <- gsub("___GAMLSSTFCE_FOOTER_HTML___", .topoplot_html_footer,
              html, fixed = TRUE)
  html
}

#' Write a dashboard HTML file and optionally open it (internal)
#'
#' Shared by [plot_gamlss_topoplot()] and [plot_gamlss_topoplots()]. Writes
#' explicit UTF-8 bytes (`enc2utf8()` + `useBytes = TRUE` over a binary
#' connection) so the output is identical regardless of the OS locale, and
#' downgrades a browser-launch failure to a warning so a successful write is
#' never turned into a hard error by a headless environment.
#'
#' @param html The complete HTML document text.
#' @param file Path to write.
#' @param open Open the written file via [utils::browseURL()].
#'
#' @return `file`, invisibly.
#'
#' @keywords internal
#' @noRd
write_topoplot_html <- function(html, file, open) {
  con <- base::file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(enc2utf8(html), con, useBytes = TRUE)
  if (open) {
    tryCatch(
      utils::browseURL(file),
      error = function(e) {
        warning("Could not open browser: ", conditionMessage(e),
                call. = FALSE)
      })
  }
  invisible(file)
}

#' Build the self-contained single-map dashboard HTML (internal)
#'
#' Orchestrates [topoplot_layout()], `gamlss_topoplot_feature_defs()`,
#' `gamlss_topoplot_annotation()`, `gamlss_topoplot_eyebrow()` and
#' `build_gamlss_topoplot_electrodes()` into the JSON payload consumed by
#' the embedded JS (TopoCore + the single-map app from
#' `R/topoplot_html_assets.R`), then renders the skeleton via
#' `render_topoplot_skeleton()`.
#'
#' @param positions As in [plot_gamlss_topoplot()].
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#' @param resolved The `resolve_gamlss_topoplot_field()` result for this
#'   call - supplies the dashboard's *initial* feature (`resolved$what`) and
#'   default title (`resolved$label`); every available feature beyond that
#'   is still embedded and switchable client-side.
#' @param main,counts As in [plot_gamlss_topoplot()].
#'
#' @return A character scalar: the complete HTML document text.
#'
#' @keywords internal
#' @noRd
build_gamlss_topoplot_html <- function(positions, tfce, raw, resolved, main,
                                       counts) {
  layout <- topoplot_layout(positions)
  feats  <- gamlss_topoplot_feature_defs(tfce, raw)

  annotation <- if (counts) {
    gamlss_topoplot_annotation(tfce, raw, nrow(layout))
  } else {
    NULL
  }
  eyebrow <- gamlss_topoplot_eyebrow(tfce, raw)
  title   <- if (is.null(main)) resolved$label else main

  electrode_records <- build_gamlss_topoplot_electrodes(layout, feats, tfce, raw)

  feature_payload <- lapply(feats, function(f) {
    list(key = f$key, label = f$label, pField = f$p_field, mark = f$mark)
  })
  names(feature_payload) <- NULL  # force a JSON array, not an object

  # `title`/`eyebrow` are deliberately not duplicated into the JSON payload:
  # they are already baked into the HTML head/heading above via their own
  # (HTML-escaped) placeholders, and the dashboard JS never reads them back
  # out of TOPO_DATA. `annotation` is the one meta field the JS does use
  # (for the counts line), so it is the one kept here.
  data_payload <- list(
    meta = list(annotation = annotation, nElectrodes = nrow(layout)),
    features = feature_payload,
    defaultFeature = resolved$what,
    electrodes = electrode_records
  )

  render_topoplot_skeleton(
    .topoplot_html_skeleton, title, eyebrow,
    paste0(.topoplot_html_js_core, "\n", .topoplot_html_js_single),
    to_json(data_payload))
}

#' Build the self-contained multi-map dashboard HTML (internal)
#'
#' The multi-map counterpart of `build_gamlss_topoplot_html()`, behind
#' [plot_gamlss_topoplots()]`(interactive = TRUE)`. Accepts the same `x`
#' shapes as the static path (numeric vectors, [run_gamlss_raw_pvalues()]
#' results, [run_gamlss_tfce()]-shaped results; a hierarchical result must
#' already have `.meta` dropped by the caller) and builds one panel per
#' element, all sharing one electrode layout. The projected positions are
#' embedded once (`base`) and merged with each panel's per-electrode
#' values/markers/tooltips client-side.
#'
#' Unlike the static path (which forwards `what` to every panel and errors
#' on a panel that lacks it), an explicit `what` here is a soft preference:
#' panels that have it start there, panels that don't start on their own
#' default - the dashboard's statistic selector supersedes hard failure.
#'
#' @param x,positions,what,titles As in [plot_gamlss_topoplots()] (`x`
#'   already `.meta`-stripped and length-validated, `titles` already
#'   resolved/recycled by the caller).
#' @param main Dashboard title; `NULL` for the default.
#'
#' @return A character scalar: the complete HTML document text.
#'
#' @keywords internal
#' @noRd
build_gamlss_topoplots_html <- function(x, positions, what, titles, main) {
  layout <- topoplot_layout(positions)
  n <- length(x)

  panels <- vector("list", n)
  for (i in seq_len(n)) {
    el <- x[[i]]
    ti <- as.character(titles[i])

    if (is.numeric(el)) {
      v <- align_to_layout(el, layout, "values")
      electrodes <- lapply(seq_len(nrow(layout)), function(j) {
        list(values = list(values = unname(v[j])),
            filled = FALSE, ringed = FALSE,
            tooltip = list(value = unname(v[j])))
      })
      panels[[i]] <- list(
        title = ti,
        features = list(list(key = "values", label = "value",
                             pField = FALSE, mark = NULL)),
        defaultFeature = "values",
        annotation = NULL,
        electrodes = electrodes)
    } else if (is.list(el) &&
               (!is.null(el$raw_pvalues) || !is.null(el$pvalues))) {
      # Same dispatch rule as the static path: a raw_pvalues field marks a
      # run_gamlss_raw_pvalues() result, else pvalues marks a tfce result.
      if (!is.null(el$raw_pvalues)) {
        raw_i  <- el
        tfce_i <- NULL
      } else {
        tfce_i <- el
        raw_i  <- NULL
      }
      feats <- gamlss_topoplot_feature_defs(tfce_i, raw_i)
      recs  <- build_gamlss_topoplot_electrodes(layout, feats, tfce_i, raw_i)
      electrodes <- lapply(recs, function(r) {
        r[c("values", "filled", "ringed", "tooltip")]
      })
      feature_payload <- lapply(feats, function(f) {
        list(key = f$key, label = f$label, pField = f$p_field, mark = f$mark)
      })
      names(feature_payload) <- NULL
      default <- if (what != "auto" && what %in% names(feats)) {
        what
      } else {
        names(feats)[1]
      }
      panels[[i]] <- list(
        title = ti,
        features = feature_payload,
        defaultFeature = default,
        annotation = gamlss_topoplot_annotation(tfce_i, raw_i, nrow(layout)),
        electrodes = electrodes)
    } else {
      stop(sprintf(paste0(
        "Element %d ('%s') is neither a numeric vector nor a ",
        "run_gamlss_tfce() / run_gamlss_raw_pvalues() result."),
        i, ti))
    }
  }

  base <- lapply(seq_len(nrow(layout)), function(j) {
    list(id = layout$electrode[j], label = layout$label[j],
        x = layout$x[j], y = layout$y[j])
  })

  title   <- if (is.null(main)) "Scalp topoplots" else main
  eyebrow <- sprintf("%d maps, %d electrodes", n, nrow(layout))

  data_payload <- list(
    meta = list(nPanels = n, nElectrodes = nrow(layout)),
    base = base,
    panels = panels
  )

  render_topoplot_skeleton(
    .topoplot_html_multi_skeleton, title, eyebrow,
    paste0(.topoplot_html_js_core, "\n", .topoplot_html_js_multi),
    to_json(data_payload))
}
