#' MalAvi host species matched to the clootl (eBird) taxonomy
#'
#' A key linking the unique host species names in the bundled MalAvi
#' \dQuote{Hosts and Sites Table} to the avian taxonomy used by the \pkg{clootl}
#' package (the eBird/Clements taxonomy underlying the McTavish et al. 2025 avian
#' phylogeny). It is produced by \code{\link{match_taxonomy}}.
#'
#' The bundled clootl taxonomy year is reported by
#' \code{\link{clootl_taxonomy_version}}. The \code{match_type} column records how
#' each name matched: \code{"manual"} was hand-resolved by the package maintainer
#' (\code{data-raw/manual_taxonomy.csv}); \code{"exact"} matched an eBird
#' scientific name directly;
#' \code{"synonym:IOC"}, \code{"synonym:BirdLife"}, and
#' \code{"synonym:HowardMoore"} matched via the IOC, BirdLife, or Howard & Moore
#' names that clootl carries, and the \code{"-lump"} forms of those three
#' (\code{"synonym:BirdLife-lump"} and so on) matched a name that the authority
#' treats as a full species but eBird folds into a broader one -- so the MalAvi
#' host concept is narrower than the eBird species it maps to;
#' \code{"reassigned:genus"} matched within the same genus after allowing for
#' Latin gender agreement (e.g. \emph{Saxicola maura} to \emph{S. maurus});
#' \code{"reassigned:family"} and
#' \code{"reassigned:order"} matched by specific epithet (allowing for Latin
#' gender agreement) within the host's MalAvi family or order, recovering genus
#' reassignments; \code{"legacy"} matched via the hand-curated key from the
#' original \code{malaviR} (an old, possibly out-of-date choice worth
#' double-checking); \code{"generic"} are names that cannot map to a single
#' species (e.g. ending in \dQuote{sp.} or hybrids); and \code{"none"} are
#' binomials with no match in the bundled taxonomy.
#'
#' A name match is not a concept match, and the family/order steps are the ones to
#' watch. They rest on MalAvi's \code{FAMILY_NAME}, the least maintained field in
#' the release: where MalAvi files a genus under an old family, the pool becomes
#' the current membership of that family name and a single species with the same epithet can be matched by mistake.
#' Version 1.1.2 corrected eight species that had been matched this way (among them
#' \emph{Tiaris obscura}, a Peruvian grassquit, to \emph{Akialoa obscura}, an
#' extinct Hawaiian honeycreeper) and added a guard that declines a genus-changing
#' match landing outside the families clootl files the MalAvi genus in. The guard
#' cannot see the cases where clootl has retired the MalAvi genus, or where the
#' false match is in the right family; those are listed for review in
#' \code{data-raw/taxonomy_audit.csv} at each rebuild.
#'
#' @format A data frame with one row per unique MalAvi host species and the
#'   following columns:
#' \describe{
#'   \item{malavi_species}{host species name as it appears in MalAvi.}
#'   \item{ebird_species}{matched eBird scientific name, or \code{NA}.}
#'   \item{ott_name}{matching tip label in the clootl phylogeny, or \code{NA}.}
#'   \item{order}{taxonomic order of the matched species, or \code{NA}.}
#'   \item{family}{taxonomic family of the matched species, or \code{NA}.}
#'   \item{match_type}{how the name matched: \code{"manual"}, \code{"exact"},
#'     \code{"synonym:IOC"}, \code{"synonym:BirdLife"},
#'     \code{"synonym:HowardMoore"}, any of those three with a \code{"-lump"}
#'     suffix, \code{"reassigned:genus"}, \code{"reassigned:family"},
#'     \code{"reassigned:order"}, \code{"legacy"}, \code{"generic"}, or
#'     \code{"none"}.}
#' }
#' @references
#' McTavish EJ, Gerbracht JA, Holder MT, Iliff MJ, Lepage D, Rasmussen PC,
#' Redelings BD, Sanchez Reyes LL, Miller ET (2025). A complete and dynamic tree
#' of birds. Proceedings of the National Academy of Sciences 122(18):
#' e2409658122. \doi{10.1073/pnas.2409658122}
#' @seealso \code{\link{match_taxonomy}}, \code{\link{clootl_taxonomy_version}}
#' @source MalAvi (\url{https://wimanet-science.github.io/web/malavi/}) host species
#'   matched to the clootl taxonomy (\url{https://github.com/eliotmiller/clootl}).
"taxonomy"
