# =============================================================================
# INTERNAL HELPERS
# =============================================================================

# Resolve coordinate columns
# If NULL, use the first three columns
#' Resolve dataframe columns
#'
#' Internal helper used by the genomic annotation functions to resolve column
#' specifications supplied either as names or numeric positions.
#'
#' @param df A data frame-like object whose columns are to be resolved.
#' @param cols Column specification. The default, `NULL`, uses the first three
#'   columns of `df`. A numeric vector is interpreted as column positions; a
#'   character vector is interpreted as column names.
#' @param label Character string used in error messages. Default is
#'   `"columns"`.
#' @param exact_n Optional integer giving the exact number of columns that must
#'   be supplied. The default, `NULL`, does not enforce a specific length.
#'
#' @return A character vector containing the resolved column names.
#'
#' @keywords internal
.resolve_columns <- function(df, cols = NULL, label = "columns", exact_n = NULL) {
	
	if (is.null(cols)) {
		if (ncol(df) < 3) {
			stop(label, ": dataframe contains fewer than three columns.")
		}
		cols <- names(df)[1:3]
	}
	
	if (is.numeric(cols)) {
		if (any(cols < 1 | cols > ncol(df))) {
			stop("Invalid column positions specified for ", label, ".")
		}
		cols <- names(df)[cols]
	}
	
	if (!is.null(exact_n) && length(cols) != exact_n) {
		stop(label, " must contain exactly ", exact_n, " columns.")
	}
	
	if (!all(cols %in% names(df))) {
		stop(
			"Columns missing for ", label, ": ",
			paste(setdiff(cols, names(df)), collapse = ", ")
		)
	}
	
	return(cols)
}


# =============================================================================
# PATH FUNCTIONS
# =============================================================================

# Set the path where the epiDELO results are stored
#' Set the epiDELO output path
#'
#' Stores the directory containing epiDELO output files in the current R
#' session. Functions such as [read_variable_pos()] and [read_regions()] use
#' this path when their `path` argument is left as `NULL`.
#'
#' @param path Character string giving an existing directory containing the
#'   epiDELO output files. The path is normalized with [normalizePath()] and
#'   therefore must exist.
#'
#' @return The normalized path, invisibly.
#'
#' @details
#' The path is stored in the R option `epidelo.output_path`. It persists only
#' for the current R session unless the user sets it again in a startup file.
#'
#' @examples
#' \dontrun{
#' set_epidelo_path("/path/to/epiDELO/output")
#' get_epidelo_path()
#' }
#'
#' @family epiDELO input/output
#' @export
set_epidelo_path <- function(path) {
	
	path <- normalizePath(path, mustWork = TRUE)
	options(epidelo.output_path = path)
	invisible(path)
}


# Retrieve current epiDELO output path
#' Get the current epiDELO output path
#'
#' Retrieves the epiDELO output directory previously stored with
#' [set_epidelo_path()].
#' 
#' Used mostly within other functions to retrieve input files.
#'
#' @param required Logical. Default is `TRUE`. If `TRUE`, the function stops
#'   when no epiDELO path has been set. If `FALSE`, it returns `NULL` instead.
#'
#' @return A character string containing the stored path, or `NULL` when no
#'   path has been set and `required = FALSE`.
#'
#' @examples
#' \dontrun{
#' set_epidelo_path("/path/to/epiDELO/output")
#' get_epidelo_path()
#' get_epidelo_path(required = FALSE)
#' }
#'
#' @family epiDELO input/output
#' @export
get_epidelo_path <- function(required = TRUE) {
	
	path <- getOption("epidelo.output_path")
	
	if (is.null(path) && required) {
		stop(
			"No epiDELO output path has been set.\n",
			"Either run set_epidelo_path() or provide path = explicitly."
		)
	}
	
	return(path)
}


# =============================================================================
# READ VARIABLE CpGs
# =============================================================================

#' Read variable CpGs from an epiDELO short-read VCF
#'
#' Locates the epiDELO short-read VCF, extracts depth and allele-count fields,
#' and calculates a methylation value for each variable CpG.
#'
#' @param path Character string giving the epiDELO output directory. The
#'   default, `NULL`, uses the path previously set with [set_epidelo_path()].
#'   An explicitly supplied path takes precedence over the stored path.
#'
#' @return A data frame/data.table with four columns:
#'   * `CHROM`: chromosome;
#'   * `POS`: genomic CpG position;
#'   * `id`: identifier in the form `CHROM:POS`;
#'   * `methylation`: methylation calculated as `(DP - AC) / DP`.
#'
#' @details
#' The function searches `path` for a single file whose name contains
#' `shortreads` and ends in `.vcf`. It stops if no matching file or more than
#' one matching file is found. `DP` and `AC` are extracted from the VCF `INFO`
#' field. The intermediate `DP` and `AC` columns are not retained in the
#' returned object.
#'
#' @examples
#' \dontrun{
#' set_epidelo_path("/path/to/epiDELO/output")
#' variable <- read_variable_pos()
#'
#' # Or provide a path explicitly
#' variable <- read_variable_pos(path = "/path/to/epiDELO/output")
#' }
#'
#' @family epiDELO input/output
#' @export
read_variable_pos <- function(path = NULL) {
	
	# Use supplied path, otherwise retrieve previously set path
	if (is.null(path)) {
		
		path <- get_epidelo_path(required = FALSE)
		
		if (is.null(path)) {
			stop(
				"No path provided and no epiDELO path has been set.\n",
				"Use set_epidelo_path() first or specify path =."
			)
		}
		
		message("Using previously set epiDELO path: ", path)
		
	} else {
		
		if (!dir.exists(path)) {
			stop("The specified path does not exist: ", path)
		}
		
		message("Reading from specified path: ", path)
	}
	
	# Find shortreads VCF file
	file <- list.files(
		path,
		pattern = "shortreads.*\\.vcf$",
		full.names = TRUE
	)
	
	if (length(file) == 0) {
		stop(
			"No file containing 'shortreads' and ending in '.vcf' ",
			"was found in: ", path
		)
	}
	
	if (length(file) > 1) {
		stop(
			"More than one matching shortreads VCF file was found:\n",
			paste(file, collapse = "\n")
		)
	}
	
	message("Reading variable positions from: ", basename(file))
	
	variable <- data.table::fread(
		file,
		skip = "#CHROM",
		header = TRUE
	)
	
	data.table::setnames(variable, "#CHROM", "CHROM")
	
	variable <- variable |>
		dplyr::mutate(
			DP = as.numeric(stringr::str_extract(INFO, "(?<=DP=)\\d+")),
			AC = as.numeric(stringr::str_extract(INFO, "(?<=AC=)\\d+")),
			methylation = (DP - AC) / DP,
			id = paste0(CHROM, ":", POS)
		) |>
		dplyr::select(CHROM, POS, id, methylation)
	
	return(variable)
}


# =============================================================================
# READ EPIDELO REGIONS
# =============================================================================

#' Read epiDELO deconvoluted regions
#'
#' Reads the multi-cluster epiDELO region table and, optionally, the one-cluster
#' region table from an epiDELO output directory.
#'
#' @param include_mono Logical. Default is `TRUE`, in which case
#'   `OneClusterRegions.txt` is read and appended to
#'   `MultiClusterRegions_ARI.txt`. If `FALSE`, only the multi-cluster regions
#'   are returned.
#' @param path Character string giving the epiDELO output directory. The
#'   default, `NULL`, uses the path previously set with [set_epidelo_path()].
#'   An explicitly supplied path takes precedence over the stored path.
#'
#' @return A data frame containing the epiDELO region information. The
#'   coordinate columns `seqnames`, `start`, and `end` are standardized to
#'   character/integer types, a `region_id` column of the form
#'   `seqnames:start` is added, and the `combination` column is removed.
#'
#' @details
#' The expected filenames are `MultiClusterRegions_ARI.txt` and, when
#' `include_mono = TRUE`, `OneClusterRegions.txt`.
#'
#' @examples
#' \dontrun{
#' set_epidelo_path("/path/to/epiDELO/output")
#' regions <- read_regions()
#' regions_multi <- read_regions(include_mono = FALSE)
#' }
#'
#' @family epiDELO input/output
#' @export
read_regions <- function(include_mono = TRUE, path = NULL) {
	
	# Use supplied path, otherwise retrieve previously set path
	if (is.null(path)) {
		
		path <- get_epidelo_path(required = FALSE)
		
		if (is.null(path)) {
			stop(
				"No path provided and no epiDELO path has been set.\n",
				"Use set_epidelo_path() first or specify path =."
			)
		}
		
		message("Using previously set epiDELO path: ", path)
		
	} else {
		
		if (!dir.exists(path)) {
			stop("The specified path does not exist: ", path)
		}
		
		message("Reading from specified path: ", path)
	}
	
	regions <- utils::read.table(
		file.path(path, "MultiClusterRegions_ARI.txt"),
		header = TRUE
	)
	
	if (include_mono) {
		
		regions_mono <- utils::read.table(
			file.path(path, "OneClusterRegions.txt"),
			header = TRUE
		)
		
		regions <- dplyr::bind_rows(regions, regions_mono)
		message("Including one-cluster regions")
		
	} else {
		message("Processing >1 cluster regions only")
	}
	
	# region_id preserves the original order of the region files
	regions_df <- regions |>
		dplyr::mutate(
			seqnames = as.character(seqnames),
			start = as.integer(start),
			end = as.integer(end),
			region_id = paste0(seqnames, ":", start)
		) |>
		dplyr::select(-combination)
	
	return(regions_df)
}


# =============================================================================
# ANNOTATE POSITIONS BY GENOMIC OVERLAP
# =============================================================================

#' Annotate genomic positions or intervals by overlap
#'
#' Adds annotation information to a data frame of genomic positions or
#' intervals by overlapping them with one or more annotation sources.
#'
#' @param positions_df Data frame containing the query genomic positions or
#'   intervals. The original columns and row order are retained in the output.
#' @param folder Optional character string giving a directory containing
#'   annotation files. Exactly one of `folder`, `files`, or `objects` must be
#'   supplied. When `folder` is used, files are selected with `pattern`.
#' @param files Optional character vector of annotation file paths. Exactly one
#'   of `folder`, `files`, or `objects` must be supplied.
#' @param objects Optional annotation data frame, or list of annotation data
#'   frames already loaded in R. Exactly one of `folder`, `files`, or `objects`
#'   must be supplied. A single data frame is automatically wrapped in a list.
#' @param pattern Optional regular expression passed to [list.files()] when
#'   `folder` is used. Default is `NULL`, which does not restrict filenames.
#' @param pos_colnames Query coordinate columns in `positions_df`, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns.
#'   Numeric positions or character column names can be supplied. For point
#'   coordinates such as CpGs, the same position column can be supplied as both
#'   start and end, for example `c("CHROM", "POS", "POS")`.
#' @param overlap_colnames Annotation coordinate columns, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns
#'   of each annotation source. Numeric positions or character names are
#'   accepted.
#' @param value_cols Columns from each annotation source to transfer to the
#'   output. The default, `NULL`, transfers all non-coordinate columns. A
#'   numeric or character vector selects specific columns. Set to `FALSE` to
#'   transfer no annotation values, for example when only `overlap_col` is
#'   required.
#' @param overlap_col Optional character string giving the name of a logical
#'   TRUE/FALSE overlap column to add. Default is `NULL`, so no Boolean overlap
#'   column is created. With multiple annotation sources, the source name is
#'   appended to this base name.
#' @param bed Logical or logical vector. Default is `FALSE`. If `TRUE`, the
#'   annotation start coordinate is increased by 1 before overlap, converting
#'   a BED-style 0-based start to the 1-based coordinates used by `GRanges`.
#'   Supply either one value for all sources or one value per source.
#' @param has_colnames Logical passed to `data.table::fread()` for file-based
#'   annotation sources. Default is `TRUE`. Set to `FALSE` for headerless files
#'   such as standard BED files.
#' @param source_names Optional character vector containing one name per
#'   annotation source. Default is `NULL`: file sources use filenames without
#'   extensions; named object lists use their list names; unnamed object lists
#'   use `annotation1`, `annotation2`, and so on. Names are made unique.
#' @param multi_hit Character string controlling positions that overlap more
#'   than one distinct annotation value. Default is `"error"`. Use `"first"`
#'   to keep the first distinct value or `"collapse"` to concatenate distinct
#'   values.
#' @param collapse_sep Character separator used when
#'   `multi_hit = "collapse"`. Default is `";"`.
#'
#' @return A data frame containing all original columns of `positions_df` plus
#'   the requested annotation and/or overlap columns. With multiple annotation
#'   sources, transferred value columns are named as
#'   `valueColumn_sourceName`.
#'
#' @details
#' Overlaps are computed with [GenomicRanges::findOverlaps()] and strand is
#' ignored. If no value columns are transferred and `overlap_col` is also
#' `NULL`, the function stops because no output annotation would be produced.
#'
#' For `multi_hit = "error"`, repeated overlaps carrying the same annotation
#' value are allowed; an error is raised only when a query position receives
#' more than one distinct non-missing value for the same annotation column.
#'
#' @examples
#' \dontrun{
#' # Annotate CpGs with a headerless BED file
#' annotated <- annotate_overlaps(
#'   positions_df = variable,
#'   files = "annotation.bed",
#'   pos_colnames = c("CHROM", "POS", "POS"),
#'   overlap_colnames = c(1, 2, 3),
#'   value_cols = 4,
#'   bed = TRUE,
#'   has_colnames = FALSE
#' )
#'
#' # Add only a TRUE/FALSE overlap flag
#' flagged <- annotate_overlaps(
#'   positions_df = variable,
#'   objects = regions,
#'   pos_colnames = c("CHROM", "POS", "POS"),
#'   value_cols = FALSE,
#'   overlap_col = "in_region"
#' )
#' }
#'
#' @family genomic annotation
#' @export
annotate_overlaps <- function(
	positions_df,
	folder = NULL,
	files = NULL,
	objects = NULL,
	pattern = NULL,
	pos_colnames = NULL,
	overlap_colnames = NULL,
	value_cols = NULL,
	overlap_col = NULL,
	bed = FALSE,
	has_colnames = TRUE,
	source_names = NULL,
	multi_hit = c("error", "first", "collapse"),
	collapse_sep = ";"
) {
	
	multi_hit <- match.arg(multi_hit)
	
	# =========================================================================
	# PREPARE POSITIONS
	# =========================================================================
	
	positions_df <- as.data.frame(positions_df)
	original_positions_df <- positions_df
	
	pos_colnames <- .resolve_columns(
		positions_df,
		pos_colnames,
		label = "pos_colnames",
		exact_n = 3
	)
	
	positions_df$seqnames <- as.character(positions_df[[pos_colnames[1]]])
	positions_df$start <- as.integer(positions_df[[pos_colnames[2]]])
	positions_df$end <- as.integer(positions_df[[pos_colnames[3]]])
	
	positions_gr <- GenomicRanges::makeGRangesFromDataFrame(
		positions_df,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end",
		keep.extra.columns = FALSE
	)
	
	output <- original_positions_df
	
	# =========================================================================
	# DETERMINE ANNOTATION SOURCES
	# =========================================================================
	
	supplied <- c(!is.null(folder), !is.null(files), !is.null(objects))
	
	if (sum(supplied) != 1) {
		stop("Specify exactly one of: folder, files, or objects.")
	}
	
	if (!is.null(folder)) {
		
		if (!dir.exists(folder)) {
			stop("Annotation folder does not exist: ", folder)
		}
		
		files <- list.files(
			folder,
			pattern = pattern,
			full.names = TRUE
		)
		
		if (length(files) == 0) {
			stop("No annotation files were found in: ", folder)
		}
	}
	
	if (!is.null(files)) {
		
		if (!all(file.exists(files))) {
			missing_files <- files[!file.exists(files)]
			stop(
				"The following annotation files do not exist:\n",
				paste(missing_files, collapse = "\n")
			)
		}
		
		sources <- as.list(files)
		source_type <- rep("file", length(sources))
		
		if (is.null(source_names)) {
			source_names <- tools::file_path_sans_ext(basename(files))
		}
	}
	
	if (!is.null(objects)) {
		
		if (is.data.frame(objects)) {
			objects <- list(annotation = objects)
		}
		
		if (!is.list(objects)) {
			stop("objects must be a dataframe or a list of dataframes.")
		}
		
		sources <- objects
		source_type <- rep("object", length(sources))
		
		if (is.null(source_names)) {
			if (!is.null(names(objects)) && all(names(objects) != "")) {
				source_names <- names(objects)
			} else {
				source_names <- paste0("annotation", seq_along(objects))
			}
		}
	}
	
	if (length(source_names) != length(sources)) {
		stop("source_names must contain one name per annotation source.")
	}
	
	source_names <- make.unique(source_names)
	
	# =========================================================================
	# BED SETTINGS
	# =========================================================================
	
	if (length(bed) == 1) {
		bed_flags <- rep(bed, length(sources))
	} else if (length(bed) == length(sources)) {
		bed_flags <- bed
	} else {
		stop("bed must be either one TRUE/FALSE value or one value per annotation source.")
	}
	
	# =========================================================================
	# PROCESS EACH ANNOTATION SOURCE
	# =========================================================================
	
	for (i in seq_along(sources)) {
		
		source_name <- source_names[i]
		message("Processing annotation: ", source_name)
		
		# ---------------------------------------------------------------------
		# Read annotation
		# ---------------------------------------------------------------------
		
		if (source_type[i] == "file") {
			
			message("  Reading: ", sources[[i]])
			
			annotation_df <- data.table::fread(
				sources[[i]],
				header = has_colnames,
				data.table = FALSE
			)
			
		} else {
			annotation_df <- as.data.frame(sources[[i]])
		}
		
		if (ncol(annotation_df) < 3) {
			stop(
				"Annotation source '",
				source_name,
				"' contains fewer than 3 columns."
			)
		}
		
		# ---------------------------------------------------------------------
		# Resolve annotation coordinates
		# ---------------------------------------------------------------------
		
		annotation_cols <- .resolve_columns(
			annotation_df,
			overlap_colnames,
			label = "overlap_colnames",
			exact_n = 3
		)
		
		seq_col <- annotation_cols[1]
		start_col <- annotation_cols[2]
		end_col <- annotation_cols[3]
		
		annotation_df$seqnames <- as.character(annotation_df[[seq_col]])
		annotation_df$start <- as.integer(annotation_df[[start_col]])
		annotation_df$end <- as.integer(annotation_df[[end_col]])
		
		if (bed_flags[i]) {
			annotation_df$start <- annotation_df$start + 1L
			message("  BED coordinates: start + 1")
		}
		
		# =========================================================================
		# DETERMINE COLUMNS TO TRANSFER
		# =========================================================================
		
		original_coordinate_cols <- c(seq_col, start_col, end_col)
		
		if (identical(value_cols, FALSE)) {
			
			selected_value_cols <- character(0)
			
		} else if (is.null(value_cols)) {
			
			selected_value_cols <- setdiff(
				names(annotation_df),
				c(original_coordinate_cols, "seqnames", "start", "end")
			)
			
		} else {
			
			if (is.numeric(value_cols)) {
				
				if (any(value_cols < 1 | value_cols > ncol(annotation_df))) {
					stop("One or more value_cols positions are invalid.")
				}
				
				selected_value_cols <- names(annotation_df)[value_cols]
				
			} else {
				selected_value_cols <- value_cols
			}
			
			missing_cols <- setdiff(selected_value_cols, names(annotation_df))
			
			if (length(missing_cols) > 0) {
				stop(
					"Annotation columns not found in ",
					source_name,
					": ",
					paste(missing_cols, collapse = ", ")
				)
			}
		}
		
		if (length(selected_value_cols) == 0 && is.null(overlap_col)) {
			stop(
				"No annotation columns are being transferred for ",
				source_name,
				". Set value_cols or specify overlap_col."
			)
		}
		
		# =========================================================================
		# FIND OVERLAPS
		# =========================================================================
		
		annotation_gr <- GenomicRanges::makeGRangesFromDataFrame(
			annotation_df,
			seqnames.field = "seqnames",
			start.field = "start",
			end.field = "end",
			keep.extra.columns = FALSE
		)
		
		hits <- GenomicRanges::findOverlaps(
			query = positions_gr,
			subject = annotation_gr,
			ignore.strand = TRUE
		)
		
		query_hits <- S4Vectors::queryHits(hits)
		subject_hits <- S4Vectors::subjectHits(hits)
		
		message(
			"  ",
			length(unique(query_hits)),
			" / ",
			nrow(positions_df),
			" positions overlap"
		)
		
		# =========================================================================
		# TRUE/FALSE OVERLAP COLUMN
		# =========================================================================
		
		if (!is.null(overlap_col)) {
			
			overlap_values <- rep(FALSE, nrow(output))
			overlap_values[unique(query_hits)] <- TRUE
			
			if (length(sources) == 1) {
				new_col <- overlap_col
			} else {
				new_col <- paste0(overlap_col, "_", source_name)
			}
			
			output[[new_col]] <- overlap_values
		}
		
		# =========================================================================
		# TRANSFER ANNOTATION VALUES
		# =========================================================================
		
		if (length(selected_value_cols) > 0) {
			
			hit_dt <- data.table::data.table(
				query_index = query_hits,
				subject_index = subject_hits
			)
			
			for (value_col in selected_value_cols) {
				
				if (length(sources) == 1) {
					new_col <- value_col
				} else {
					new_col <- paste0(value_col, "_", source_name)
				}
				
				if (nrow(hit_dt) == 0) {
					output[[new_col]] <- NA
					next
				}
				
				values <- annotation_df[[value_col]][hit_dt$subject_index]
				
				# -----------------------------------------------------------------
				# ERROR OR FIRST
				# -----------------------------------------------------------------
				
				if (multi_hit %in% c("error", "first")) {
					
					tmp <- data.table::data.table(
						query_index = hit_dt$query_index,
						value = values
					)
					
					tmp <- tmp[!is.na(value)]
					tmp <- unique(tmp, by = c("query_index", "value"))
					
					if (multi_hit == "error") {
						
						n_values <- tmp[, .N, by = query_index]
						problematic <- n_values[N > 1]
						
						if (nrow(problematic) > 0) {
							stop(
								nrow(problematic),
								" query positions overlap multiple different values ",
								"in source '", source_name,
								"' for column '", value_col, "'."
							)
						}
					}
					
					tmp <- tmp[!duplicated(query_index)]
					
					result <- annotation_df[[value_col]][
						rep(NA_integer_, nrow(output))
					]
					
					result[tmp$query_index] <- tmp$value
					output[[new_col]] <- result
				}
				
				# -----------------------------------------------------------------
				# COLLAPSE MULTIPLE VALUES
				# -----------------------------------------------------------------
				
				if (multi_hit == "collapse") {
					
					tmp <- data.table::data.table(
						query_index = hit_dt$query_index,
						value = as.character(values)
					)
					
					tmp <- tmp[!is.na(value)]
					tmp <- unique(tmp, by = c("query_index", "value"))
					
					collapsed <- tmp[
						,
						.(value = paste(value, collapse = collapse_sep)),
						by = query_index
					]
					
					result <- rep(NA_character_, nrow(output))
					result[collapsed$query_index] <- collapsed$value
					output[[new_col]] <- result
				}
			}
		}
	}
	
	return(output)
}


# =============================================================================
# ADD BULK DATA BY EXACT POSITION MATCH
# =============================================================================

#' Add bulk data by exact genomic position match
#'
#' Adds one or more columns from a bulk dataset to a set of genomic positions
#' using exact matching of the specified coordinate columns.
#'
#' @param positions_df Data frame containing the positions to annotate.
#' @param bulk_df Data frame containing the bulk data to add.
#' @param pos_colnames Columns in `positions_df` used for matching. Can be
#'   column names or numeric positions. If `NULL`, the first three columns
#'   are used.
#' @param bulk_colnames Columns in `bulk_df` used for matching. Can be
#'   column names or numeric positions. If `NULL`, the first three columns
#'   are used.
#' @param value_cols Columns from `bulk_df` to add. If `NULL`, all columns
#'   except the matching columns are added.
#' @param suffix Suffix added when a column being transferred already exists
#'   in `positions_df`. Default is `"_bulk"`.
#' @param duplicate How duplicated matching positions in `bulk_df` should be
#'   handled. `"error"` stops the function; `"first"` keeps the first
#'   occurrence.
#'
#' @return A data frame containing the original positions and the matched
#'   bulk-data columns.
#'
#' @export
add_bulk_data <- function(
	positions_df,
	bulk_df,
	pos_colnames = NULL,
	bulk_colnames = NULL,
	value_cols = NULL,
	suffix = "_bulk",
	duplicate = c("error", "first")
) {
	
	duplicate <- match.arg(duplicate)
	
	positions_df <- as.data.frame(positions_df)
	bulk_df <- as.data.frame(bulk_df)
	
	# =========================================================================
	# RESOLVE MATCHING COLUMNS
	# =========================================================================
	
	pos_colnames <- .resolve_columns(
		positions_df,
		pos_colnames,
		label = "pos_colnames"
	)
	
	bulk_colnames <- .resolve_columns(
		bulk_df,
		bulk_colnames,
		label = "bulk_colnames"
	)
	
	if (length(pos_colnames) != length(bulk_colnames)) {
		stop(
			"pos_colnames and bulk_colnames must contain the same number of columns."
		)
	}
	
	# =========================================================================
	# SELECT COLUMNS TO ADD
	# =========================================================================
	
	if (is.null(value_cols)) {
		
		value_cols <- setdiff(
			names(bulk_df),
			bulk_colnames
		)
		
	} else if (is.numeric(value_cols)) {
		
		value_cols <- names(bulk_df)[value_cols]
	}
	
	if (!all(value_cols %in% names(bulk_df))) {
		stop(
			"Columns missing from bulk_df: ",
			paste(
				setdiff(value_cols, names(bulk_df)),
				collapse = ", "
			)
		)
	}
	
	if (length(value_cols) == 0) {
		stop("No columns remain to add from bulk_df.")
	}
	
	# =========================================================================
	# CREATE STANDARDIZED MATCHING KEYS
	# =========================================================================
	
	pos_dt <- data.table::copy(
		data.table::as.data.table(positions_df)
	)
	
	bulk_dt <- data.table::copy(
		data.table::as.data.table(bulk_df)
	)
	
	key_names <- paste0(
		".match_",
		seq_along(pos_colnames)
	)
	
	for (i in seq_along(pos_colnames)) {
		
		data.table::set(
			pos_dt,
			j = key_names[i],
			value = pos_dt[[pos_colnames[i]]]
		)
		
		data.table::set(
			bulk_dt,
			j = key_names[i],
			value = bulk_dt[[bulk_colnames[i]]]
		)
	}
	
	# =========================================================================
	# CHECK DUPLICATED POSITIONS IN BULK DATA
	# =========================================================================
	
	duplicated_bulk <- bulk_dt[
		,
		.N,
		by = key_names
	][N > 1]
	
	if (nrow(duplicated_bulk) > 0) {
		
		if (duplicate == "error") {
			stop(
				nrow(duplicated_bulk),
				" positions occur more than once in bulk_df. ",
				"Use duplicate = 'first' if you want to keep the first occurrence."
			)
		}
		
		if (duplicate == "first") {
			bulk_dt <- unique(
				bulk_dt,
				by = key_names
			)
		}
	}
	
	# =========================================================================
	# PREPARE BULK DATA
	# =========================================================================
	
	bulk_keep <- bulk_dt[
		,
		c(key_names, value_cols),
		with = FALSE
	]
	
	existing <- intersect(
		value_cols,
		names(pos_dt)
	)
	
	new_value_names <- ifelse(
		value_cols %in% existing,
		paste0(value_cols, suffix),
		value_cols
	)
	
	data.table::setnames(
		bulk_keep,
		old = value_cols,
		new = new_value_names
	)
	
	# =========================================================================
	# EXACT POSITION MATCH
	# =========================================================================
	
	data.table::set(
		pos_dt,
		j = ".original_order",
		value = seq_len(nrow(pos_dt))
	)
	
	output <- merge(
		pos_dt,
		bulk_keep,
		by = key_names,
		all.x = TRUE,
		sort = FALSE
	)
	
	data.table::setorder(
		output,
		.original_order
	)
	
	output[
		,
		c(key_names, ".original_order") := NULL
	]
	
	message(
		"Matched ",
		sum(!is.na(output[[new_value_names[1]]])),
		" / ",
		nrow(output),
		" positions"
	)
	
	return(as.data.frame(output))
}


# =============================================================================
# ADD REGION OVERLAP FRACTIONS / COUNTS
# =============================================================================

#' Calculate annotation overlap fractions and counts per region
#'
#' Summarizes the overlap between a set of genomic regions and one annotation
#' track as covered-base fractions, numbers of overlapping annotation
#' intervals, or both.
#'
#' @param regions_df Data frame containing the query genomic regions.
#' @param file Optional path to an annotation file. Exactly one of `file` or
#'   `object` must be supplied.
#' @param object Optional annotation data frame already loaded in R. Exactly one
#'   of `file` or `object` must be supplied.
#' @param region_colnames Coordinate columns in `regions_df`, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns.
#'   Numeric positions or character names are accepted.
#' @param overlap_colnames Coordinate columns in the annotation, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns.
#'   Numeric positions or character names are accepted.
#' @param category_col Optional annotation column defining mutually exclusive
#'   categories. Default is `NULL`, in which case overall annotation overlap is
#'   calculated without using any additional annotation columns. Supply one
#'   numeric column position or one character column name to obtain
#'   category-specific fractions/counts.
#' @param bed Logical. Default is `FALSE`. If `TRUE`, 1 is added to annotation
#'   start coordinates before overlap, converting a BED-style 0-based start to
#'   the 1-based convention used by `GRanges`.
#' @param has_colnames Logical passed to `data.table::fread()` when `file` is
#'   used. Default is `TRUE`; use `FALSE` for headerless files.
#' @param mode Character string specifying the summary to return. Default is
#'   `"fraction"`. Use `"count"` for interval counts or `"both"` for both
#'   fractions and counts.
#' @param prefix Character prefix for category-specific fraction columns.
#'   Default is `"fraction_"`. It is used only when `category_col` is supplied.
#' @param count_prefix Character prefix for category-specific count columns.
#'   Default is `"n_"`. It is used only when `category_col` is supplied.
#' @param check_disjoint Logical. Default is `TRUE`. When fractions are being
#'   calculated, the function checks that annotation intervals do not overlap
#'   one another, because overlapping annotation intervals would count some
#'   genomic bases more than once. This check is not applied in count-only mode.
#'
#' @return The original `regions_df` with summary columns appended.
#'
#' @details
#' With `category_col = NULL`:
#' * fraction mode adds `fraction_overlap` and `fraction_unmapped`;
#' * count mode adds `n_overlap`;
#' * `mode = "both"` adds all three.
#'
#' With `category_col` specified, separate columns are created for each
#' category, using `prefix` and/or `count_prefix`, and fraction mode additionally
#' includes `fraction_unmapped`. Category column names are passed through
#' [make.names()]. Missing category values are not allowed.
#'
#' Fraction values are based on the exact number of overlapping genomic bases
#' divided by the width of each query region. Counts represent the number of
#' annotation intervals overlapping each region, irrespective of overlap width.
#'
#' @examples
#' \dontrun{
#' # Overall fraction of each region covered by a BED annotation
#' region_overlap <- add_region_fractions(
#'   regions_df = regions,
#'   file = "annotation.bed",
#'   bed = TRUE,
#'   has_colnames = FALSE
#' )
#'
#' # Category-specific fractions and counts
#' region_states <- add_region_fractions(
#'   regions_df = regions,
#'   object = chromatin_states,
#'   category_col = "state",
#'   mode = "both"
#' )
#' }
#'
#' @family genomic annotation
#' @export
add_region_fractions <- function(
	regions_df,
	file = NULL,
	object = NULL,
	region_colnames = NULL,
	overlap_colnames = NULL,
	category_col = NULL,
	bed = FALSE,
	has_colnames = TRUE,
	mode = c("fraction", "count", "both"),
	prefix = "fraction_",
	count_prefix = "n_",
	check_disjoint = TRUE
) {
	
	mode <- match.arg(mode)
	
	# =========================================================================
	# CHECK INPUT
	# =========================================================================
	
	if (sum(c(!is.null(file), !is.null(object))) != 1) {
		stop("Specify exactly one of: file or object.")
	}
	
	# =========================================================================
	# PREPARE REGIONS
	# =========================================================================
	
	regions_df <- as.data.frame(regions_df)
	output <- regions_df
	
	region_colnames <- .resolve_columns(
		regions_df,
		region_colnames,
		label = "region_colnames",
		exact_n = 3
	)
	
	regions_internal <- data.frame(
		seqnames = as.character(regions_df[[region_colnames[1]]]),
		start = as.integer(regions_df[[region_colnames[2]]]),
		end = as.integer(regions_df[[region_colnames[3]]])
	)
	
	regions_gr <- GenomicRanges::makeGRangesFromDataFrame(
		regions_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end",
		keep.extra.columns = FALSE
	)
	
	region_width <- IRanges::width(regions_gr)
	
	# =========================================================================
	# READ ANNOTATION
	# =========================================================================
	
	if (!is.null(file)) {
		
		if (!file.exists(file)) {
			stop("Annotation file does not exist: ", file)
		}
		
		message("Reading annotation: ", file)
		
		annotation_df <- data.table::fread(
			file,
			header = has_colnames,
			data.table = FALSE
		)
		
	} else {
		annotation_df <- as.data.frame(object)
	}
	
	if (ncol(annotation_df) < 3) {
		stop("Annotation data contains fewer than three columns.")
	}
	
	# =========================================================================
	# RESOLVE ANNOTATION COLUMNS
	# =========================================================================
	
	annotation_cols <- .resolve_columns(
		annotation_df,
		overlap_colnames,
		label = "overlap_colnames",
		exact_n = 3
	)
	
	seq_col <- annotation_cols[1]
	start_col <- annotation_cols[2]
	end_col <- annotation_cols[3]
	
	annotation_internal <- data.frame(
		seqnames = as.character(annotation_df[[seq_col]]),
		start = as.integer(annotation_df[[start_col]]),
		end = as.integer(annotation_df[[end_col]])
	)
	
	if (!is.null(category_col)) {
		
		if (is.numeric(category_col)) {
			
			if (
				length(category_col) != 1 ||
				category_col < 1 ||
				category_col > ncol(annotation_df)
			) {
				stop("Invalid category_col position.")
			}
			
			category_name <- names(annotation_df)[category_col]
			
		} else {
			
			if (!category_col %in% names(annotation_df)) {
				stop("category_col '", category_col, "' was not found.")
			}
			
			category_name <- category_col
		}
		
		annotation_internal$category <- as.character(
			annotation_df[[category_name]]
		)
		
		if (anyNA(annotation_internal$category)) {
			stop("NA values were found in the annotation category column.")
		}
		
		all_categories <- sort(unique(annotation_internal$category))
	}
	
	if (bed) {
		annotation_internal$start <- annotation_internal$start + 1L
		message("BED coordinates: start + 1")
	}
	
	# =========================================================================
	# CREATE ANNOTATION GRANGES
	# =========================================================================
	
	annotation_gr <- GenomicRanges::makeGRangesFromDataFrame(
		annotation_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end",
		keep.extra.columns = FALSE
	)
	
	if (
		check_disjoint &&
		mode %in% c("fraction", "both") &&
		!GenomicRanges::isDisjoint(annotation_gr, ignore.strand = TRUE)
	) {
		stop(
			"Annotation intervals overlap. This would cause genomic bases ",
			"to be counted more than once when calculating fractions."
		)
	}
	
	# =========================================================================
	# FIND OVERLAPS
	# =========================================================================
	
	hits <- GenomicRanges::findOverlaps(
		query = regions_gr,
		subject = annotation_gr,
		ignore.strand = TRUE
	)
	
	query_hits <- S4Vectors::queryHits(hits)
	subject_hits <- S4Vectors::subjectHits(hits)
	
	message(
		length(unique(query_hits)),
		" / ",
		nrow(regions_df),
		" regions overlap the annotation"
	)
	
	# =========================================================================
	# INITIALIZE OUTPUT COLUMNS
	# =========================================================================
	
	if (mode %in% c("fraction", "both")) {
		
		output$fraction_unmapped <- 1
		
		if (is.null(category_col)) {
			output$fraction_overlap <- 0
		} else {
			for (category in all_categories) {
				output[[make.names(paste0(prefix, category))]] <- 0
			}
		}
	}
	
	if (mode %in% c("count", "both")) {
		
		if (is.null(category_col)) {
			output$n_overlap <- 0L
		} else {
			for (category in all_categories) {
				output[[make.names(paste0(count_prefix, category))]] <- 0L
			}
		}
	}
	
	if (length(hits) == 0) {
		return(output)
	}
	
	# =========================================================================
	# COUNT OVERLAPS
	# =========================================================================
	
	if (mode %in% c("count", "both")) {
		
		if (is.null(category_col)) {
			
			count_dt <- data.table::data.table(
				region_index = query_hits
			)[
				,
				.(n_overlap = .N),
				by = region_index
			]
			
			output$n_overlap[count_dt$region_index] <- count_dt$n_overlap
			
		} else {
			
			count_dt <- data.table::data.table(
				region_index = query_hits,
				category = annotation_internal$category[subject_hits]
			)[
				,
				.(n = .N),
				by = .(region_index, category)
			]
			
			count_wide <- data.table::dcast(
				count_dt,
				region_index ~ category,
				value.var = "n",
				fill = 0
			)
			
			for (category in all_categories) {
				
				new_col <- make.names(paste0(count_prefix, category))
				values <- integer(nrow(output))
				
				if (category %in% names(count_wide)) {
					values[count_wide$region_index] <- count_wide[[category]]
				}
				
				output[[new_col]] <- values
			}
		}
	}
	
	# =========================================================================
	# CALCULATE FRACTIONS
	# =========================================================================
	
	if (mode %in% c("fraction", "both")) {
		
		overlap_bp <- IRanges::width(
			GenomicRanges::pintersect(
				regions_gr[query_hits],
				annotation_gr[subject_hits],
				ignore.strand = TRUE
			)
		)
		
		if (is.null(category_col)) {
			
			overlap_dt <- data.table::data.table(
				region_index = query_hits,
				overlap_bp = overlap_bp
			)[
				,
				.(overlap_bp = sum(overlap_bp)),
				by = region_index
			]
			
			output$fraction_overlap[overlap_dt$region_index] <-
				overlap_dt$overlap_bp / region_width[overlap_dt$region_index]
			
			output$fraction_unmapped <- 1 - output$fraction_overlap
			
		} else {
			
			overlap_dt <- data.table::data.table(
				region_index = query_hits,
				category = annotation_internal$category[subject_hits],
				overlap_bp = overlap_bp
			)[
				,
				.(overlap_bp = sum(overlap_bp)),
				by = .(region_index, category)
			]
			
			overlap_dt[
				,
				fraction := overlap_bp / region_width[region_index]
			]
			
			fraction_wide <- data.table::dcast(
				overlap_dt,
				region_index ~ category,
				value.var = "fraction",
				fill = 0
			)
			
			for (category in all_categories) {
				
				new_col <- make.names(paste0(prefix, category))
				values <- rep(0, nrow(output))
				
				if (category %in% names(fraction_wide)) {
					values[fraction_wide$region_index] <- fraction_wide[[category]]
				}
				
				output[[new_col]] <- values
			}
			
			mapped_bp <- overlap_dt[
				,
				.(mapped_bp = sum(overlap_bp)),
				by = region_index
			]
			
			output$fraction_unmapped[mapped_bp$region_index] <-
				1 - (
					mapped_bp$mapped_bp /
						region_width[mapped_bp$region_index]
				)
		}
		
		# Clean tiny floating-point differences
		output$fraction_unmapped[
			abs(output$fraction_unmapped) < 1e-12
		] <- 0
		
		output$fraction_unmapped[
			abs(output$fraction_unmapped - 1) < 1e-12
		] <- 1
	}
	
	return(output)
}


# =============================================================================
# SUMMARIZE CpG METHYLATION WITHIN REGIONS
# =============================================================================
#' Summarize epiDELO variable-CpG methylation within regions
#'
#' Calculates, for each genomic region, the fraction of epiDELO variable CpGs
#' whose methylation falls within one or more user-defined methylation ranges.
#'
#' @param regions_df Data frame containing the genomic regions to summarize.
#' @param path Character string giving the epiDELO output directory. The
#'   default, `NULL`, is passed to [read_variable_pos()], which then uses the
#'   path previously set with [set_epidelo_path()].
#' @param region_colnames Coordinate columns in `regions_df`, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns.
#'   Numeric positions or character names are accepted.
#' @param methylation_ranges Methylation interval(s) on the 0--1 scale. The
#'   default is `c(0.25, 0.75)`. Supply either a numeric vector of exactly two
#'   values or a list of such vectors. Named list elements define the suffixes
#'   used in output column names. Unnamed ranges are automatically named from
#'   their limits. Reversed limits are automatically sorted with [range()].
#' @param boundary Character string controlling inclusion of range boundaries.
#'   The current default is `"both"` because it is the first choice in the
#'   function definition. Available values are:
#'   * `"both"`: `lower <= x <= upper`;
#'   * `"lower"`: `lower <= x < upper`;
#'   * `"upper"`: `lower < x <= upper`;
#'   * `"neither"`: `lower < x < upper`.
#' @param include_n_cpg Logical. Default is `TRUE`, adding an `n_cpg` column
#'   containing the number of non-missing variable-CpG methylation values used
#'   for each region. If `FALSE`, this column is omitted.
#'
#' @return The original `regions_df`, optionally with `n_cpg`, plus one
#'   `fraction_<range>` column for each methylation range. Regions with no
#'   usable CpG methylation values retain `NA` in fraction columns.
#'
#' @details
#' Variable CpGs are read internally with [read_variable_pos()] and treated as
#' single-base genomic positions using `CHROM` and `POS`. Methylation ranges
#' must lie between 0 and 1. Fractions are calculated among non-missing
#' variable-CpG methylation values located within each region.
#'
#' When multiple adjacent ranges are supplied, consider the `boundary` setting
#' carefully to avoid assigning a CpG that lies exactly on a shared boundary to
#' more than one range.
#'
#' @examples
#' \dontrun{
#' # Default intermediate range
#' regions_meth <- summarize_cpg_methylation(regions)
#'
#' # Several named methylation ranges
#' regions_meth <- summarize_cpg_methylation(
#'   regions_df = regions,
#'   methylation_ranges = list(
#'     low = c(0, 0.25),
#'     intermediate = c(0.25, 0.75),
#'     high = c(0.75, 1)
#'   ),
#'   boundary = "lower"
#' )
#' }
#'
#' @family methylation summaries
#' @export
summarize_cpg_methylation <- function(
	regions_df,
	path = NULL,
	region_colnames = NULL,
	methylation_ranges = c(0.25, 0.75),
	boundary = c("both", "lower", "upper", "neither"),
	include_n_cpg = TRUE
) {
	
	boundary <- match.arg(boundary)
	
	# =========================================================================
	# READ VARIABLE CpGs
	# =========================================================================
	
	variable <- read_variable_pos(path = path)
	
	# =========================================================================
	# RESOLVE REGION COORDINATE COLUMNS
	# =========================================================================
	
	regions_df <- as.data.frame(regions_df)
	
	region_colnames <- .resolve_columns(
		regions_df,
		region_colnames,
		label = "region_colnames",
		exact_n = 3
	)
	
	# =========================================================================
	# PREPARE METHYLATION RANGES
	# =========================================================================
	
	if (is.numeric(methylation_ranges)) {
		methylation_ranges <- list(methylation_ranges)
	}
	
	if (!is.list(methylation_ranges)) {
		stop("methylation_ranges must be a numeric vector of length 2 or a list of ranges.")
	}
	
	for (i in seq_along(methylation_ranges)) {
		
		if (
			!is.numeric(methylation_ranges[[i]]) ||
			length(methylation_ranges[[i]]) != 2
		) {
			stop("Each methylation range must contain exactly two numeric values.")
		}
		
		methylation_ranges[[i]] <- range(methylation_ranges[[i]])
		
		if (
			methylation_ranges[[i]][1] < 0 ||
			methylation_ranges[[i]][2] > 1
		) {
			stop("Methylation ranges must be between 0 and 1.")
		}
	}
	
	range_names <- names(methylation_ranges)
	
	if (is.null(range_names) || any(range_names == "")) {
		range_names <- vapply(
			methylation_ranges,
			function(x) paste0(x[1], "_", x[2]),
			character(1)
		)
	}
	
	# =========================================================================
	# CREATE GRANGES
	# =========================================================================
	
	regions_internal <- data.frame(
		seqnames = as.character(regions_df[[region_colnames[1]]]),
		start = as.integer(regions_df[[region_colnames[2]]]),
		end = as.integer(regions_df[[region_colnames[3]]])
	)
	
	cpg_internal <- data.frame(
		seqnames = as.character(variable$CHROM),
		start = as.integer(variable$POS),
		end = as.integer(variable$POS),
		methylation = as.numeric(variable$methylation)
	)
	
	regions_gr <- GenomicRanges::makeGRangesFromDataFrame(
		regions_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end"
	)
	
	cpg_gr <- GenomicRanges::makeGRangesFromDataFrame(
		cpg_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end"
	)
	
	# =========================================================================
	# FIND CpGs WITHIN REGIONS
	# =========================================================================
	
	hits <- GenomicRanges::findOverlaps(
		query = regions_gr,
		subject = cpg_gr,
		ignore.strand = TRUE
	)
	
	query_hits <- S4Vectors::queryHits(hits)
	subject_hits <- S4Vectors::subjectHits(hits)
	
	message(
		length(unique(query_hits)),
		" / ",
		nrow(regions_df),
		" regions contain at least one variable CpG"
	)
	
	output <- regions_df
	
	if (include_n_cpg) {
		output$n_cpg <- 0L
	}
	
	for (range_name in range_names) {
		output[[make.names(paste0("fraction_", range_name))]] <- NA_real_
	}
	
	if (length(hits) == 0) {
		return(output)
	}
	
	# =========================================================================
	# PREPARE CpG METHYLATION VALUES
	# =========================================================================
	
	methylation_dt <- data.table::data.table(
		region_index = query_hits,
		methylation = cpg_internal$methylation[subject_hits]
	)
	
	methylation_dt <- methylation_dt[!is.na(methylation)]
	
	if (include_n_cpg) {
		
		counts <- methylation_dt[
			,
			.(n_cpg = .N),
			by = region_index
		]
		
		output$n_cpg[counts$region_index] <- counts$n_cpg
	}
	
	# =========================================================================
	# CALCULATE FRACTION WITHIN EACH RANGE
	# =========================================================================
	
	for (i in seq_along(methylation_ranges)) {
		
		lower <- methylation_ranges[[i]][1]
		upper <- methylation_ranges[[i]][2]
		
		if (boundary == "both") {
			in_range <- methylation_dt$methylation >= lower &
				methylation_dt$methylation <= upper
			
		} else if (boundary == "lower") {
			in_range <- methylation_dt$methylation >= lower &
				methylation_dt$methylation < upper
			
		} else if (boundary == "upper") {
			in_range <- methylation_dt$methylation > lower &
				methylation_dt$methylation <= upper
			
		} else {
			in_range <- methylation_dt$methylation > lower &
				methylation_dt$methylation < upper
		}
		
		range_dt <- data.table::data.table(
			region_index = methylation_dt$region_index,
			in_range = in_range
		)
		
		range_fraction <- range_dt[
			,
			.(fraction = mean(in_range)),
			by = region_index
		]
		
		new_col <- make.names(
			paste0("fraction_", range_names[i])
		)
		
		output[[new_col]][range_fraction$region_index] <-
			range_fraction$fraction
	}
	
	return(output)
}


# =============================================================================
# SUMMARISE VALUES FROM MODKIT OUTPUT
# =============================================================================
#' Add Modkit methylation to epiDELO variable CpGs
#'
#' Reads a per-strand Modkit pileup file, collapses the two strands to a single
#' CpG coordinate, calculates methylation, and adds the resulting Modkit values
#' to a variable-CpG data frame.
#'
#' @param variable_df Optional data frame containing the CpGs to retain. The
#'   default is `NULL`, in which case [read_variable_pos()] is called using
#'   `path`.
#' @param modkit_file Character string giving the Modkit per-strand pileup file
#'   to read. This argument has no default and must be supplied.
#' @param path Character string giving the epiDELO output directory, used only
#'   when `variable_df = NULL`. Default is `NULL`, allowing
#'   [read_variable_pos()] to use the path previously set with
#'   [set_epidelo_path()].
#' @param variable_colnames Two columns in `variable_df` containing chromosome
#'   and 1-based CpG position, in that order. Default is
#'   `c("CHROM", "POS")`. Numeric positions or character names are accepted.
#' @param methylation_col Character string giving the output column name for
#'   Modkit methylation. Default is `"modkit_methylation"`.
#' @param coverage_col Character string giving the output column name for
#'   collapsed Modkit coverage. Default is `"modkit_coverage"`.
#'
#' @return A data frame containing all columns from `variable_df` plus the
#'   requested coverage and methylation columns. CpGs not found in the Modkit
#'   data receive `NA`.
#'
#' @details
#' The function reads Modkit columns 1, 2, 5, 6, and 12 and interprets them as
#' chromosome, start, coverage, strand, and methylated count, respectively.
#'
#' To collapse the two strands of the same CpG, the working site is initially
#' the Modkit start coordinate; minus-strand sites are shifted by `-1`. Coverage
#' and methylated counts are then summed by chromosome/site. The collapsed site
#' is converted to the 1-based CpG position with `POS = site + 1`, and
#' methylation is calculated as `meth / coverage`.
#'
#' Only CpGs present in `variable_df` (or in the epiDELO variable-CpG table read
#' internally) are returned.
#'
#' @examples
#' \dontrun{
#' variable_modkit <- add_modkit_methylation(
#'   variable_df = variable,
#'   modkit_file = "pileup_bslike_perStrand.bed"
#' )
#'
#' # Read the epiDELO variable CpGs automatically
#' variable_modkit <- add_modkit_methylation(
#'   modkit_file = "pileup_bslike_perStrand.bed",
#'   path = "/path/to/epiDELO/output"
#' )
#' }
#'
#' @family Modkit integration
#' @export
add_modkit_methylation <- function(
	variable_df = NULL,
	modkit_file,
	path = NULL,
	variable_colnames = c("CHROM", "POS"),
	methylation_col = "modkit_methylation",
	coverage_col = "modkit_coverage"
) {
	
	# =========================================================================
	# GET VARIABLE CpGs
	# =========================================================================
	
	if (is.null(variable_df)) {
		variable_df <- read_variable_pos(path = path)
	}
	
	variable_df <- as.data.frame(variable_df)
	
	if (is.numeric(variable_colnames)) {
		variable_colnames <- names(variable_df)[variable_colnames]
	}
	
	if (length(variable_colnames) != 2) {
		stop("variable_colnames must contain chromosome and position.")
	}
	
	if (!all(variable_colnames %in% names(variable_df))) {
		stop(
			"Missing columns in variable_df: ",
			paste(setdiff(variable_colnames, names(variable_df)), collapse = ", ")
		)
	}
	
	# =========================================================================
	# READ MODKIT PER-STRAND OUTPUT
	# =========================================================================
	
	if (!file.exists(modkit_file)) {
		stop("Modkit file does not exist: ", modkit_file)
	}
	
	message("Reading Modkit file: ", basename(modkit_file))
	
	modkit <- data.table::fread(
		modkit_file,
		header = FALSE,
		select = c(1, 2, 5, 6, 12)
	)
	
	data.table::setnames(
		modkit,
		c("chr", "start", "coverage", "strand", "meth")
	)
	
	modkit[, start := as.integer(start)]
	modkit[, coverage := as.numeric(coverage)]
	modkit[, meth := as.numeric(meth)]
	
	# =========================================================================
	# COLLAPSE + AND - STRANDS TO CpGs
	# =========================================================================
	
	modkit[, site := start]
	modkit[strand == "-", site := site - 1L]
	
	collapsed <- modkit[
		,
		.(
			coverage = sum(coverage),
			meth = sum(meth)
		),
		by = .(chr, site)
	]
	
	# Convert BED-style position to the 1-based CpG position
	collapsed[, POS := site + 1L]
	collapsed[, methylation := meth / coverage]
	
	# =========================================================================
	# MATCH TO VARIABLE CpGs
	# =========================================================================
	
	variable_dt <- data.table::as.data.table(
		data.table::copy(variable_df)
	)
	
	data.table::set(
		variable_dt,
		j = ".chr",
		value = as.character(variable_dt[[variable_colnames[1]]])
	)
	
	data.table::set(
		variable_dt,
		j = ".pos",
		value = as.integer(variable_dt[[variable_colnames[2]]])
	)
	
	mapped <- collapsed[
		variable_dt,
		on = .(chr = .chr, POS = .pos),
		.(coverage, methylation)
	]
	
	data.table::set(
		variable_dt,
		j = coverage_col,
		value = mapped$coverage
	)
	
	data.table::set(
		variable_dt,
		j = methylation_col,
		value = mapped$methylation
	)
	
	variable_dt[, c(".chr", ".pos") := NULL]
	
	message(
		"Matched ",
		sum(!is.na(variable_dt[[methylation_col]])),
		" / ",
		nrow(variable_dt),
		" variable CpGs"
	)
	
	return(as.data.frame(variable_dt))
}



# =============================================================================
# SUMMARISE VALUES FROM MODKIT OUTPUT PER REGION
# =============================================================================
#' Summarize Modkit methylation within genomic regions
#'
#' Calculates, for each genomic region, the fraction of variable CpGs with
#' available Modkit methylation whose values fall within one or more specified
#' methylation ranges.
#'
#' @param regions_df Data frame containing the genomic regions to summarize.
#' @param modkit_df Optional precomputed data frame, typically the output of
#'   [add_modkit_methylation()]. The default is `NULL`. If supplied, it is used
#'   directly and `modkit_file`, `variable_df`, and `path` are not needed.
#' @param modkit_file Optional path to a Modkit per-strand pileup file. Default
#'   is `NULL`. It is required when `modkit_df` is not supplied and is passed to
#'   [add_modkit_methylation()].
#' @param variable_df Optional variable-CpG data frame passed to
#'   [add_modkit_methylation()] when `modkit_df = NULL`. Default is `NULL`, in
#'   which case variable CpGs are read from the epiDELO output.
#' @param path Character string giving the epiDELO output directory, used when
#'   `modkit_df = NULL` and `variable_df = NULL`. Default is `NULL`, allowing
#'   the previously stored epiDELO path to be used.
#' @param region_colnames Coordinate columns in `regions_df`, in the order
#'   chromosome, start, end. The default, `NULL`, uses the first three columns.
#'   Numeric positions or character names are accepted.
#' @param variable_colnames Two columns in the Modkit/variable-CpG data frame
#'   containing chromosome and CpG position, in that order. Default is
#'   `c("CHROM", "POS")`. Numeric positions or character names are accepted.
#' @param methylation_col Character string identifying the Modkit methylation
#'   column. Default is `"modkit_methylation"`.
#' @param methylation_ranges Methylation interval(s) on the 0--1 scale. Default
#'   is `list(intermediate = c(0.25, 0.75))`. A numeric vector of exactly two
#'   values or a list of two-value numeric vectors is accepted. Named list
#'   elements define output suffixes; unnamed ranges are named from their
#'   limits. Reversed limits are automatically sorted.
#' @param boundary Character string controlling inclusion of range boundaries.
#'   Default is `"lower"`. Available values are:
#'   * `"lower"`: `lower <= x < upper`;
#'   * `"both"`: `lower <= x <= upper`;
#'   * `"upper"`: `lower < x <= upper`;
#'   * `"neither"`: `lower < x < upper`.
#' @param include_n_cpg Logical. Default is `TRUE`, adding an `n_cpg` column
#'   with the number of variable CpGs in each region that have non-missing
#'   Modkit methylation. If `FALSE`, this column is omitted.
#'
#' @return The original `regions_df`, optionally with `n_cpg`, plus one
#'   `fraction_<range>` column for each requested methylation range. Regions
#'   with no usable Modkit methylation values retain `NA` in fraction columns.
#'
#' @details
#' If `modkit_df` is supplied, it takes precedence and is used directly. If it
#' is absent, `modkit_file` must be supplied and
#' [add_modkit_methylation()] is called internally.
#'
#' The denominator for each fraction is the number of variable CpGs inside the
#' region with a non-missing value in `methylation_col`, not all genomic CpGs in
#' the region.
#'
#' @examples
#' \dontrun{
#' # Reuse a previously prepared Modkit dataframe
#' regions_modkit <- summarize_modkit_methylation(
#'   regions_df = regions,
#'   modkit_df = variable_modkit
#' )
#'
#' # Or generate it directly from the Modkit file
#' regions_modkit <- summarize_modkit_methylation(
#'   regions_df = regions,
#'   variable_df = variable,
#'   modkit_file = "pileup_bslike_perStrand.bed"
#' )
#' }
#'
#' @family Modkit integration
#' @family methylation summaries
#' @export
summarize_modkit_methylation <- function(
	regions_df,
	modkit_df = NULL,
	modkit_file = NULL,
	variable_df = NULL,
	path = NULL,
	region_colnames = NULL,
	variable_colnames = c("CHROM", "POS"),
	methylation_col = "modkit_methylation",
	methylation_ranges = list(
		intermediate = c(0.25, 0.75)
	),
	boundary = c("lower", "both", "upper", "neither"),
	include_n_cpg = TRUE
) {
	
	boundary <- match.arg(boundary)
	
	# =========================================================================
	# GET MODKIT METHYLATION AT VARIABLE CpGs
	# =========================================================================
	
	if (!is.null(modkit_df)) {
		
		message("Using provided Modkit dataframe")
		variable_modkit <- as.data.frame(modkit_df)
		
		if (!methylation_col %in% names(variable_modkit)) {
			stop(
				"Methylation column '",
				methylation_col,
				"' was not found in modkit_df."
			)
		}
		
	} else {
		
		if (is.null(modkit_file)) {
			stop(
				"No modkit_df or modkit_file provided. ",
				"Provide an existing Modkit dataframe or specify modkit_file."
			)
		}
		
		message("No Modkit dataframe provided; generating it from file")
		
		variable_modkit <- add_modkit_methylation(
			variable_df = variable_df,
			modkit_file = modkit_file,
			path = path,
			variable_colnames = variable_colnames,
			methylation_col = methylation_col,
			coverage_col = "modkit_coverage"
		)
	}
	
	# =========================================================================
	# RESOLVE COORDINATES
	# =========================================================================
	
	regions_df <- as.data.frame(regions_df)
	
	region_colnames <- .resolve_columns(
		regions_df,
		region_colnames,
		label = "region_colnames",
		exact_n = 3
	)
	
	if (is.numeric(variable_colnames)) {
		variable_colnames <- names(variable_modkit)[variable_colnames]
	}
	
	if (length(variable_colnames) != 2) {
		stop("variable_colnames must contain chromosome and position.")
	}
	
	if (!all(variable_colnames %in% names(variable_modkit))) {
		stop(
			"Missing columns in Modkit dataframe: ",
			paste(
				setdiff(variable_colnames, names(variable_modkit)),
				collapse = ", "
			)
		)
	}
	
	# =========================================================================
	# PREPARE METHYLATION RANGES
	# =========================================================================
	
	if (is.numeric(methylation_ranges)) {
		methylation_ranges <- list(methylation_ranges)
	}
	
	if (!is.list(methylation_ranges)) {
		stop(
			"methylation_ranges must be a vector of length 2 ",
			"or a list of ranges."
		)
	}
	
	for (i in seq_along(methylation_ranges)) {
		
		if (
			!is.numeric(methylation_ranges[[i]]) ||
			length(methylation_ranges[[i]]) != 2
		) {
			stop(
				"Each methylation range must contain exactly two values."
			)
		}
		
		methylation_ranges[[i]] <- range(
			methylation_ranges[[i]]
		)
		
		if (
			methylation_ranges[[i]][1] < 0 ||
			methylation_ranges[[i]][2] > 1
		) {
			stop(
				"Methylation ranges must be between 0 and 1."
			)
		}
	}
	
	range_names <- names(methylation_ranges)
	
	if (is.null(range_names) || any(range_names == "")) {
		range_names <- vapply(
			methylation_ranges,
			function(x) paste0(x[1], "_", x[2]),
			character(1)
		)
	}
	
	# =========================================================================
	# CREATE GRANGES
	# =========================================================================
	
	regions_internal <- data.frame(
		seqnames = as.character(regions_df[[region_colnames[1]]]),
		start = as.integer(regions_df[[region_colnames[2]]]),
		end = as.integer(regions_df[[region_colnames[3]]])
	)
	
	cpg_internal <- data.frame(
		seqnames = as.character(
			variable_modkit[[variable_colnames[1]]]
		),
		start = as.integer(
			variable_modkit[[variable_colnames[2]]]
		),
		end = as.integer(
			variable_modkit[[variable_colnames[2]]]
		),
		methylation = as.numeric(
			variable_modkit[[methylation_col]]
		)
	)
	
	regions_gr <- GenomicRanges::makeGRangesFromDataFrame(
		regions_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end"
	)
	
	cpg_gr <- GenomicRanges::makeGRangesFromDataFrame(
		cpg_internal,
		seqnames.field = "seqnames",
		start.field = "start",
		end.field = "end"
	)
	
	# =========================================================================
	# FIND VARIABLE CpGs WITHIN REGIONS
	# =========================================================================
	
	hits <- GenomicRanges::findOverlaps(
		query = regions_gr,
		subject = cpg_gr,
		ignore.strand = TRUE
	)
	
	query_hits <- S4Vectors::queryHits(hits)
	subject_hits <- S4Vectors::subjectHits(hits)
	
	message(
		length(unique(query_hits)),
		" / ",
		nrow(regions_df),
		" regions contain at least one variable CpG"
	)
	
	output <- regions_df
	
	if (include_n_cpg) {
		output$n_cpg <- 0L
	}
	
	for (range_name in range_names) {
		output[[make.names(paste0("fraction_", range_name))]] <- NA_real_
	}
	
	if (length(hits) == 0) {
		return(output)
	}
	
	# =========================================================================
	# KEEP CpGs WITH MODKIT METHYLATION AVAILABLE
	# =========================================================================
	
	methylation_dt <- data.table::data.table(
		region_index = query_hits,
		methylation = cpg_internal$methylation[subject_hits]
	)
	
	methylation_dt <- methylation_dt[
		!is.na(methylation)
	]
	
	if (include_n_cpg) {
		
		counts <- methylation_dt[
			,
			.(n_cpg = .N),
			by = region_index
		]
		
		output$n_cpg[counts$region_index] <- counts$n_cpg
	}
	
	# =========================================================================
	# CALCULATE FRACTION IN EACH RANGE
	# =========================================================================
	
	for (i in seq_along(methylation_ranges)) {
		
		lower <- methylation_ranges[[i]][1]
		upper <- methylation_ranges[[i]][2]
		
		if (boundary == "lower") {
			in_range <- methylation_dt$methylation >= lower &
				methylation_dt$methylation < upper
			
		} else if (boundary == "upper") {
			in_range <- methylation_dt$methylation > lower &
				methylation_dt$methylation <= upper
			
		} else if (boundary == "both") {
			in_range <- methylation_dt$methylation >= lower &
				methylation_dt$methylation <= upper
			
		} else {
			in_range <- methylation_dt$methylation > lower &
				methylation_dt$methylation < upper
		}
		
		range_dt <- data.table::data.table(
			region_index = methylation_dt$region_index,
			in_range = in_range
		)
		
		range_fraction <- range_dt[
			,
			.(fraction = mean(in_range)),
			by = region_index
		]
		
		new_col <- make.names(
			paste0("fraction_", range_names[i])
		)
		
		output[[new_col]][range_fraction$region_index] <-
			range_fraction$fraction
	}
	
	return(output)
}
