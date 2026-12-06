#######
# Secondary structures (viennaRNA)
########

#' Read a Secondary Structure
#'
#' Reads the secondary structure output of ViennaRNA.
#'
#' @param fw.out Path to a ViennaRNA secondary structure output file.
#' @return Data frame with information on secondary structures.
#' @keywords internal
read.secondary.structure.raw <- function(fw.out) {
	if (!file.exists(fw.out)) {
		stop(paste("The input file:", fw.out,
					"does not exist."))
	}
    con <- file(fw.out)
	lines <- readLines(con)
    #lines <- try(suppressWarnings(readLines(con)), silent = TRUE)
    close(con)
    if (is(lines, "try-error") || length(lines) == 0) {
        return(data.frame(Structure = character(0), deltaG = numeric(0), 
            stringsAsFactors = FALSE))
    }
    seq.idx <- seq(1, length(lines), 2)
    seqs <- lines[seq.idx]
    str.idx <- seq.idx + 1
    str <- lines[str.idx]
    str.s <- strsplit(str, split = "  \\(  ")
    expr <- "([\\.\\(\\)|x><]+)[[:space:]]\\([[[:space:]]]*(.[^\\)^[[:space:]]]*)"
    m <- stringr::str_match(str, expr)
    delta.G <- as.numeric(m[, 3])
    structure <- m[, 2]
    result <- data.frame(Structure = structure, deltaG = delta.G, stringsAsFactors = FALSE)
    # message(result)
    return(result)
}


#' Computation of Secondary Structures with ViennaRNA.
#'
#' Computes secondary structures using ViennaRNA.
#'
#' @param seqs The input sequences for which structures shall be computed.
#' @param annealing.temperature The temperature in degree Celsius 
#' at which to compute secondary structures.
#' @param constraints If provide
#' @param id An identifier for storing the files
#' @param folding.constraints Character vector specifying the folding
#' conditions for every input sequence.
#' For example the constraint \code{xxxxxx...} would forbid 
#' folding in the first 6 bases and allow folding in the last 3 bases.
#' @return A data frame with secondary structures.
#' @keywords internal
compute.structure.vienna <- function(seqs, annealing.temperature, 
                                    folding.constraints = NULL, id = "") {
    if (length(annealing.temperature) != 1) {
        stop("Can only call viennaRNA with a single annealing temperature!")
    }
    if (length(seqs) == 0) {
        return(NULL)
    }
	runID <- digest::digest(seqs, "md5")
    id <- paste0("viennaRNA", id, runID)
    #message("Computing secondary structures @ annealing temp: ", annealing.temperature)
    rna.fold <- Sys.which("RNAfold")
    if (rna.fold == "") {
        stop("ViennaRNA is not available on your system. Cannot compute secondary structures.")
    }
    # set parameters for the call to RNAfold:
    # we removed --noLP here, too slow now?
    param.string <- paste("--temp", annealing.temperature, "--noconv", "--noPS")
	input.file <- tempfile(pattern = id, fileext = ".txt")
    out.file <- tempfile(pattern = paste0("out_", id), fileext = ".txt")
	# clean up result files (prevents viennaRNA possibly appending to existing files)
	on.exit({
	    if (file.exists(out.file)) { # remove the .fold file
			file.remove(out.file)
		}
        if (file.exists(input.file)) { # remove the .txt file
            file.remove(input.file) 
        }
	})
	file.string <- paste0("--infile=", input.file, " >", out.file)
    seqs <- toupper(seqs)
    if (length(folding.constraints) != 0) {
        # add constraints to input file for viennaRNA 
        seq.records <- sapply(seq_along(seqs), function(x) paste(seqs[x], 
            folding.constraints[x], sep = "\n"))
        writeLines(seq.records, input.file)
    } else {
        # temporary file containing the input sequences for viennaRNA
        writeLines(seqs, input.file)
    }
    if (!file.exists(input.file)) {
        stop(paste("IO error for secondary structure computation. ",
                "Could not write input file for viennaRNA at:",
                input.file))
    }
    if (length(folding.constraints) != 0) {
        # -C: necessary for having constraints
        param.string <- paste(param.string, "-C", "--batch")
    }

	cmd.status <- system2(rna.fold, args = c(param.string, file.string), wait = TRUE)
    if (cmd.status != 0) {
        call <- paste0(rna.fold, " ", param.string, " ", file.string)
        stop("The RNAfold call: '", call, "' has failed with error code: '", cmd.status, ". Please check whether you have an appropriate version of 'ViennaRNA' installed.")
    }
	##################
    # viennaRNA used to append '.fold' to result files (version before 2.4.1)
	# NB: this code is still necessary (wait time before write-out is complete?) for MacOS:
    out.file.ori <- out.file
    out.file <- paste0(out.file, ".fold")
    if (file.exists(out.file.ori)) {
        out.file <- out.file.ori
    }
	#########################
	if (file.exists(out.file)) {
		  result <- read.secondary.structure.raw(out.file)
    } else {
        stop("ViennaRNA (RNAfold) did not create the expected output file: '", out.file, "'")
	}
    return(result)
}

#' Hairpins of Primers.
#'
#' Computes the free energy of the most stable hairpin of every primer with
#' Primer3's thal and its DNA parameters, for every distinct primer and
#' temperature once. For an ambiguous primer, the most stable of its variants
#' counts.
#'
#' @param sequences Primer sequences in IUPAC codes, 5' to 3'. Empty strings
#' and \code{NA} give \code{NA}, as do primers with more than 60 bases or
#' more than 1024 variants.
#' @param temperature The temperature in degrees Celsius, for every primer or
#' one for all.
#' @param pcr The PCR conditions of a \code{DesignSettings} object. Missing
#' salts are the defaults of the core.
#' @param structures Whether to return the structures.
#' @return A data frame with the free energy in kcal/mol, 0 for a primer
#' without a hairpin, and, if \code{structures}, the structure in dot-bracket
#' notation: brackets for paired bases and dots for the others.
#' @keywords internal
native_hairpins <- function(sequences, temperature, pcr = NULL,
    structures = FALSE) {
    sequences <- as.character(sequences)
    sequences[is.na(sequences)] <- ""
    temperature <- rep_len(as.numeric(temperature), length(sequences))
    if (is.null(pcr)) {
        pcr <- list(K_concentration = 0.05, Mg_concentration = 0.0015,
            primer_concentration = 2e-7)
    }
    found <- rcpp_primer_hairpins(sequences, temperature + 273.15,
        pcr_concentrations(pcr), structures, core_threads())
    colnames(found) <- c("deltaG", "Structure")
    found
}
#' Secondary Structure Computations.
#'
#' Computes the hairpins of the input primers with Primer3's thal.
#'
#' The free energy is that of the most stable hairpin at the annealing
#' temperature, in kcal/mol; 0 if the primer does not fold. Version 1 used
#' ViennaRNA, whose RNA parameters give energies about 2 kcal/mol
#' lower (more stable) than DNA parameters do at 37 degrees Celsius.
#' 
#' @param primer.df Primer data frame.
#' @param mode.directionality Direction of primers.
#' @param annealing.temperature Temperatures at which to compute secondary
#' structures, one or one for every primer.
#' @param pcr The PCR conditions of a \code{DesignSettings} object, or
#' \code{NULL}.
#' @param structures Whether to report the structures. Otherwise they are
#' \code{NA}.
#' @return Data frame with secondary structure information.
#' @keywords internal
compute.secondary.structures <- function(primer.df, mode.directionality = c("fw", "rev", "both"),
    annealing.temperature, pcr = NULL, structures = FALSE) {
    if (!is(primer.df, "Primers")) {
        stop("Please supply a valid set of primers.")
    }
    if (length(annealing.temperature) == 0) {
        stop("Please supply an annealing temperature.")
    }
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    n <- nrow(primer.df)
    annealing.temperature <- rep_len(as.numeric(annealing.temperature), n)
    fw.idx <- which(primer.df$Forward != "")
    rev.idx <- which(primer.df$Reverse != "")
    str.fw <- native_hairpins(primer.df$Forward[fw.idx],
        annealing.temperature[fw.idx], pcr, structures)
    str.rev <- native_hairpins(primer.df$Reverse[rev.idx],
        annealing.temperature[rev.idx], pcr, structures)
    out <- data.frame(Structure_fw = rep(NA_character_, n),
        Structure_rev = rep(NA_character_, n),
        Structure_deltaG_fw = rep(0, n), Structure_deltaG_rev = rep(0, n),
        stringsAsFactors = FALSE)
    if (mode.directionality == "both") {
        # NA for the direction a primer does not have
        out$Structure_deltaG_fw <- out$Structure_deltaG_rev <- NA_real_
        out$Structure_deltaG_fw[fw.idx] <- str.fw$deltaG
        out$Structure_deltaG_rev[rev.idx] <- str.rev$deltaG
        out$Structure_fw[fw.idx] <- str.fw$Structure
        out$Structure_rev[rev.idx] <- str.rev$Structure
    } else if (mode.directionality == "fw") {
        out$Structure_fw[fw.idx] <- str.fw$Structure
        out$Structure_deltaG_fw[fw.idx] <- str.fw$deltaG
    } else {
        out$Structure_rev[rev.idx] <- str.rev$Structure
        out$Structure_deltaG_rev[rev.idx] <- str.rev$deltaG
    }
    if (n > 0) {
        both <- cbind(out$Structure_deltaG_fw, out$Structure_deltaG_rev)
        out$Structure_deltaG <- ifelse(rowSums(!is.na(both)) == 0, NA_real_,
            do.call(pmin, c(as.data.frame(both), na.rm = TRUE)))
    }
    return(out)
}
