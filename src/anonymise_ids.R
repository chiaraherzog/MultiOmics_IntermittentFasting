# Anonymised participant identifiers for source data files.
#
# anon_ids(x, label) replaces participant identifiers by integers 1..n in random order.
# The permutation is seeded from the source data label (e.g. "2a", "s14d"), so
#   * re-running a sourcedata chunk gives the same ids (reproducible files), and
#   * every file gets a different permutation, so participants cannot be linked
#     across source data files.
# The global random number stream is left untouched.
#
# Usage in a sourcedata chunk:
#   source(here::here("src/anonymise_ids.R"))
#   out |>
#     dplyr::mutate(id = anon_ids(subjectId, "2a")) |>
#     dplyr::select(-subjectId) |>
#     dplyr::arrange(id)

anon_seed <- function(label) {
  codes <- utf8ToInt(as.character(label))
  as.integer(sum(codes * seq_along(codes) * 7919) %% .Machine$integer.max)
}

anon_ids <- function(x, label) {
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(anon_seed(label))
  u <- unique(as.character(x[!is.na(x)]))
  match(as.character(x), sample(u))
}
