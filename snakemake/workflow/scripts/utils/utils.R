###############################################################################
# File:           utils.R
# Purpose:        Utility/helper functions for common tasks across Nextflow R scripts
#
# Description:
#   This file defines general-purpose functions used by multiple pipeline steps,
#   such as logging, safe file reading, error handling, etc.
#
# Usage:
#   Include this file in R scripts via:
#       source(file.path(Sys.getenv("SCRIPT_DIR", "."), "utils.R"))
#
# Notes:
#   - Do not run this R file directly.
#   - Keep functions general and side-effect-free if possible.
#   - If adding new functions, document inline.
###############################################################################


# ------------------------------------------------------------------------------
# Logging
# ------------------------------------------------------------------------------

#' Log a message with a timestamp and level
#'
#' Prints a formatted, ANSI-coloured log message to the console including a
#' timestamp and log level. Supported levels are START, INFO, PLOT, WARN,
#' ERROR, DEBUG, MSG, and DONE.
#'
#' @param msg   character. The message to log.
#' @param level character. Log level label. Default is \code{"INFO"}.
#'
#' @return NULL (called for side effects).
#'
#' @examples
#' log_message("Starting analysis")
#' log_message("File not found", level = "ERROR")
log_message <- function(msg, level = "INFO") {

    timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

    color.map <- c(
        "START" = "\033[33m",
        "INFO"  = "\033[97m",
        "PLOT"  = "\033[38;5;240m",
        "WARN"  = "\033[38;5;208m",
        "ERROR" = "\033[31m",
        "DEBUG" = "\033[34m",
        "MSG"   = "\033[77m",
        "DONE"  = "\033[32m"
    )

    reset     <- "\033[0m"
    level     <- toupper(level)
    level.fmt <- sprintf("%5s", level)
    color     <- color.map[[level]] %||% "\033[37m"

    cat(sprintf("%s[%s] [%s] %s%s\n", color, timestamp, level.fmt, msg, reset))
}

# ------------------------------------------------------------------------------
# Run with logging
# ------------------------------------------------------------------------------

#' Execute an expression with structured logging and rlang tracebacks
#'
#' Evaluates an R expression while intercepting messages, warnings, and errors
#' and routing them through \code{\link{log_message}}. Warnings do not halt
#' execution; errors are logged with an rlang-style traceback before being
#' re-thrown so the calling process exits with a non-zero status.
#'
#' @param expr An R expression or code block to evaluate, typically \code{{ ... }}.
#' @param envir environment. The environment in which to evaluate \code{expr}.
#'   Defaults to \code{parent.frame()}.
#'
#' @return Invisibly returns the value of \code{expr}, or stops if \code{expr}
#'   raises an error.
#'
#' @details
#' Internally combines \code{withCallingHandlers} and \code{tryCatch} to get
#' the best of both:
#' \itemize{
#'   \item \code{withCallingHandlers} fires handlers \emph{at the signal point},
#'     so \code{rlang::trace_back()} captures the full call stack before it
#'     unwinds.
#'   \item The outer \code{tryCatch} absorbs the re-thrown error and provides
#'     a clean exit point for logging and re-throwing.
#'   \item \code{tb} is passed between the two layers via \code{<<-}.
#' }
#'
#' Handler behaviour by condition class:
#' \describe{
#'   \item{message}{Logged at level \code{"MSG"} with leading/trailing
#'     whitespace and embedded newlines stripped. The message is muffled so it
#'     does not also appear via \code{cat}/\code{message}.}
#'   \item{warning}{Logged at level \code{"WARN"} and muffled. Execution
#'     continues normally.}
#'   \item{error}{Traceback captured at signal point (inner handler), then
#'     logged at level \code{"ERROR"} and printed (outer handler) before the
#'     error is re-thrown.}
#' }
#'
#' @seealso \code{\link{log_message}}, \code{\link[rlang]{trace_back}},
#'   \code{\link{withCallingHandlers}}, \code{\link{tryCatch}}
#'
#' @examples
#' \dontrun{
#' run_with_logging({
#'   log_message("Starting task", level = "START")
#'   message("A regular message")   # routed to MSG
#'   log(-1)                        # routed to WARN
#'   stop("Something went wrong")   # routed to ERROR, then re-thrown
#' })
#' }
#'
#' @export
run_with_logging <- function(expr, envir = parent.frame()) {

    tryCatch(
        withCallingHandlers(
        eval(expr, envir = envir),

        message = function(m) {
            msg.clean <- trimws(gsub("[\n]+", " ", conditionMessage(m)))
            log_message(msg.clean, level = "MSG")
            invokeRestart("muffleMessage")
        },

        warning = function(w) {
            log_message(conditionMessage(w), level = "WARN")
            invokeRestart("muffleWarning")
        },

        error = function(e) {
            # Capture traceback here, at signal point, before tryCatch unwinds the stack
            tb <<- rlang::trace_back()
        }
        ),

        error = function(e) {
        # Stack is already unwound here, so we use the tb captured above
        log_message(paste0("Error: ", conditionMessage(e)), level = "ERROR")
        print(tb)
        # Re-throw so the pipeline actually exits non-zero
        stop(e)  
        }
    )
    invisible(NULL)
}

# ------------------------------------------------------------------------------
# Plotting
# ------------------------------------------------------------------------------

#' Save a plot to PDF and PNG
#'
#' Saves a ggplot2 (or base R) plot object to both a \code{.pdf} and a
#' \code{.png} file at 600 dpi with the specified dimensions.
#'
#' @param plot     A plot object (e.g. ggplot2 or base R).
#' @param filename character. Base filename without extension.
#' @param width    numeric. Output width in inches.
#' @param height   numeric. Output height in inches.
#'
#' @return NULL (files written to disk as a side effect).
#'
#' @examples
#' \dontrun{
#' p <- ggplot(mtcars, aes(x = wt, y = mpg)) + geom_point()
#' plot_pdf_and_png(p, "my_plot", width = 6, height = 4)
#' }
plot_pdf_and_png <- function(plot, filename, width, res = 600, height) {

    pdf(file = paste0(filename, ".pdf"), width = width, height = height)
    print(plot)
    dev.off()

    png(
        file  = paste0(filename, ".png"),
        width = width, height = height,
        res   = res, units = "in"
    )
    print(plot)
    dev.off()
}


# ------------------------------------------------------------------------------
# File system
# ------------------------------------------------------------------------------

#' Create output directories
#'
#' Iterates over a vector of directory paths and creates any that do not
#' already exist. Parent directories are created recursively.
#'
#' @param outdirs character vector. Paths of directories to create.
#'
#' @return NULL (called for side effects).
#'
#' @examples
#' \dontrun{
#' make_outdirs(c("output", "figures"))
#' }
make_outdirs <- function(outdirs) {
    for (dir in outdirs) {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
}


#' Load a delimited table from disk
#'
#' Reads a \code{.csv}, \code{.tsv}, or \code{.txt} file into a data frame.
#' The delimiter is inferred from the file extension unless \code{sep} is
#' supplied explicitly. Returns \code{NULL} silently if \code{file} is an
#' empty string.
#'
#' @param file character. Path to the input file.
#' @param sep  character or NULL. Field separator. If \code{NULL} (default),
#'   the separator is inferred from the file extension:
#'   \code{","} for \code{.csv} and \code{"\t"} for \code{.tsv} / \code{.txt}.
#'
#' @return A data frame, or \code{NULL} if \code{file == ""}.
#'
#' @examples
#' \dontrun{
#' tbl <- load_table("data/samples.csv")
#' }
load_table <- function(file, sep = NULL) {

    if (file == "") return(NULL)

    ext <- tools::file_ext(file)

    if (is.null(sep)) {
        sep <- switch(
            ext,
            csv = ",",
            tsv = "\t",
            txt = "\t",
            stop("Unsupported file extension: ", ext)
        )
    }

    message(paste("Loading:", file))
    read.table(file, sep = sep, header = TRUE)
}


# ------------------------------------------------------------------------------
# Argument handling
# ------------------------------------------------------------------------------

#' Null-coalescing operator
#'
#' Returns \code{a} if it is not \code{NULL}, otherwise returns \code{b}.
#'
#' @param a An R object.
#' @param b Fallback value returned when \code{a} is \code{NULL}.
#'
#' @return \code{a} if non-NULL, else \code{b}.
#'
#' @examples
#' NULL %||% "default"   # "default"
#' "value" %||% "default" # "value"
`%||%` <- function(a, b) if (!is.null(a)) a else b


#' Check that an argument belongs to a set of valid choices
#'
#' Stops with an informative error if \code{arg} is not one of the allowed
#' \code{choices}; otherwise returns \code{arg} invisibly.
#'
#' @param arg     The value to check.
#' @param choices character vector. The set of permitted values.
#'
#' @return \code{arg} (invisibly), if valid.
#'
#' @examples
#' check_args("pca", choices = c("pca", "umap", "tsne"))
check_args <- function(arg, choices) {
    if (!arg %in% choices) {
        stop(sprintf("Argument must be one of: %s", paste(choices, collapse = ", ")))
    }
    invisible(arg)
}


#' Validate required arguments and assign them to an environment
#'
#' Ensures that \code{args} contains exactly the names listed in
#' \code{required} — no more, no fewer — then assigns each value into
#' \code{envir}. The calling function's name is prepended to error messages
#' when \code{fun.name} is supplied.
#'
#' @param args     list. Named list of arguments to validate.
#' @param required character vector. Names of all required arguments.
#' @param envir    environment. Destination for the assigned values.
#'   Defaults to the caller's frame (\code{parent.frame()}).
#' @param fun.name character or NULL. Name of the calling function, used to
#'   prefix error messages. Default is \code{NULL}.
#'
#' @return NULL invisibly. Arguments are assigned into \code{envir} as a
#'   side effect.
#'
#' @examples
#' \dontrun{
#' validate_and_extract_args(
#'   list(a = 1, b = 2),
#'   required  = c("a", "b"),
#'   fun.name  = "my_func"
#' )
#' }
validate_and_extract_args <- function(args, required, envir = parent.frame(), fun.name = NULL) {

    prefix <- if (!is.null(fun.name)) paste0("[", fun.name, "] ") else ""

    unexpected <- setdiff(names(args), required)
    if (length(unexpected) > 0) {
        stop(prefix, "Unexpected argument(s): ", paste(unexpected, collapse = ", "))
    }

    missing.args <- setdiff(required, names(args))
    if (length(missing.args) > 0) {
        stop(prefix, "Missing required argument(s): ", paste(missing.args, collapse = ", "))
    }

    for (v in required) {
        assign(v, args[[v]], envir = envir)
    }
    invisible(NULL)
}


# ------------------------------------------------------------------------------
# Metadata
# ------------------------------------------------------------------------------

#' Add derived metadata columns to a data frame
#'
#' Iterates over a named specification list and appends new columns to
#' \code{meta_df}. Each entry in \code{spec} defines a new column name and
#' describes how its values are derived from one or more existing columns via
#' a lookup table (\code{rules}). An optional \code{levels} vector converts
#' the result to an ordered factor.
#'
#' @param meta_df data.frame. The metadata table to augment.
#' @param spec    list. A named list where each element corresponds to a new
#'   column and contains:
#'   \describe{
#'     \item{source_column / source_columns}{character (vector). One or more
#'       column names in \code{meta_df} used as lookup keys.}
#'     \item{rules}{named character vector. Maps key values (or
#'       comma-joined composite keys) to output values.}
#'     \item{levels}{character vector (optional). If provided, the new column
#'       is coerced to a factor with these levels.}
#'   }
#'
#' @return The input \code{meta_df} with additional columns appended.
#'
#' @examples
#' \dontrun{
#' spec <- list(
#'   condition = list(
#'     source_column = "sample_type",
#'     rules  = c(T = "tumour", N = "normal"),
#'     levels = c("normal", "tumour")
#'   )
#' )
#' meta_df <- add_metadata(meta_df, spec)
#' }
add_metadata <- function(meta_df, spec) {

    for (new_col in names(spec)) {

        s      <- spec[[new_col]]
        cols   <- s$source_columns %||% s$source_column
        rules  <- s$rules
        levels <- s$levels %||% NULL

        if (length(cols) == 1) {
        meta_df[[new_col]] <- unname(rules[as.character(meta_df[[cols]])])
        } else {
        keys               <- apply(meta_df[, cols, drop = FALSE], 1,
                                    function(x) paste(x, collapse = ","))
        meta_df[[new_col]] <- unname(rules[keys])
        }

        if (!is.null(levels)) {
        meta_df[[new_col]] <- factor(meta_df[[new_col]], levels = levels)
        }
    }

    return(meta_df)
}