#' Save a plot to both PDF and PNG (600 dpi) formats
#'
#' This function takes a ggplot (or base R plot) object and saves it
#' to both a `.pdf` and `.png` file with the specified dimensions.
#'
#' @param plot The plot object to be saved. e.g. a ggplot2 plot or base R plot.
#' @param filename A character string specifying the base filename (without extension).
#' @param width The width of the output image in inches.
#' @param height The height of the output image in inches.
#'
#' @return Saves files to disk. No return value.
#' @examples
#' \dontrun{
#' library(ggplot2)
#' p = ggplot(mtcars, aes(x = wt, y = mpg)) + geom_point()
#' plot_pdf_and_png(p, "my_plot", width = 6, height = 4)
#' }
plot_pdf_and_png <- function(
    plot,
    filename,
    width,
    height
) {
    # Save as PDF
    pdf(
        file = paste0(filename, ".pdf"),
        width = width,
        height = height
    )
    print(plot)
    dev.off()

    # Save as 600 dpi PNG
    png(
        file = paste0(filename, ".png"),
        width = width,
        height = height,
        res = 600,
        units = "in"
    )
    print(plot)
    dev.off()
}

#' Create all output directories
#'
#' This function takes a list or vector of directory paths (relative)
#' and creates any of the directories that do not exist (recursively)
#'
#' @param outdirs List or vector of directory paths
#'
#' @return NULL
#' @examples
#' \dontrun{
#' dirs = c('output', 'figures')
#' make_outdirs(outdirs = dirs)
make_outdirs = function(
    outdirs
) {
    for (dir in outdirs) {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
}

#' Function name.
#'
#' One-line summary of the function's purpose.
#' 
#' Extended description of the function and its purpose.
#'
#' @param x numeric. A single numeric value or vector of numeric values.
#' @param y integer. A single integer value or vector of integers.
#' @param z logical. A TRUE/FALSE flag to toggle behavior.
#' @param name character. A single string value (e.g., a filename or label).
#' @param names character vector. A vector of names.
#' 
#' @return character. The result of the computation, or NULL if failed.
#'
#' @examples
#' \dontrun{
#' result = function_name(file = "input.txt", verbose = TRUE)
#' }
# log_msg = function(
#     message,
#     level = "INFO",
#     timestamp = Sys.time(),
#     fmt = "%Y-%m-%d %H:%M:%S"
# ) {
#   ts = format(timestamp, fmt)
#   message(sprintf("[%s] [%s] %s", toupper(level), ts, message))
# }
log_msg = function(
    message,
    level = "INFO",
    timestamp = Sys.time(),
    tag = NULL,
    fmt = "%Y-%m-%d %H:%M:%S"
) {  
  ts = format(timestamp, fmt)
  level = toupper(level)
  
  # Build optional tag string
  tag_str = if (!is.null(tag)) paste0("[", tag, "] ") else ""
  
  # Final log line: timestamp first, then level, optional tag, then message
  msg = sprintf("[%s] [%s] %s%s", ts, level, tag_str, message)
  
  message(msg)
}

#' Function name.
#'
#' One-line summary of the function's purpose.
#' 
#' Extended description of the function and its purpose.
#'
#' @param x numeric. A single numeric value or vector of numeric values.
#' @param y integer. A single integer value or vector of integers.
#' @param z logical. A TRUE/FALSE flag to toggle behavior.
#' @param name character. A single string value (e.g., a filename or label).
#' @param names character vector. A vector of names.
#' 
#' @return character. The result of the computation, or NULL if failed.
#'
#' @examples
#' \dontrun{
#' result = function_name(file = "input.txt", verbose = TRUE)
#' }
check_args = function(
    arg,
    choices
) {

  if (!arg %in% choices) {
    stop(
        sprintf(
            "Argument must be one of: %s", paste(choices, collapse = ", ")
        )
    )
  }

  return(arg)
}

make_project_name = function(
    seu.name.1,
    seu.obj.1.criteria,
    seu.name.2,
    seu.obj.2.criteria,
    project.version
) {
    project.name = paste0(
        seu.name.1,
        stringr::str_remove(paste0('_', paste0(unname(unlist(seu.obj.1.criteria)), collapse = '_')), '_+$'),
        '__and__',  
        seu.name.2,
        stringr::str_remove(paste0('_', paste0(unname(unlist(seu.obj.2.criteria)), collapse = '_')), '_+$'),
        '__',
        project.version
    )

    return(project.name)
}

#' Validate and extract required arguments with function context
#'
#' Ensures all required arguments are present, no unexpected arguments exist,
#' and assigns them to the specified environment. Includes the function name in error messages.
#'
#' @param args list. A named list of arguments to validate and extract.
#' @param required character vector. Names of required arguments.
#' @param envir environment. The environment where the arguments should be assigned.
#' @param fun.name character. Name of the calling function, used in error messages.
#'
#' @return Invisibly returns NULL. Assigns validated arguments into the environment.
#'
#' @examples
#' \dontrun{
#' args = list(a = 1, b = 2, c = 3)
#' validate_and_extract_args(args, required = c("a","b"), fun.name = "my_func")
#' }
validate_and_extract_args = function(
    args,
    required,
    envir = parent.frame(),
    fun.name
) {
    prefix <- if (!is.null(fun.name)) paste0("[", fun.name, "] ") else ""

    # Check for unexpected arguments
    unexpected <- setdiff(names(args), required)
    if (length(unexpected) > 0) {
        stop(prefix, "Unexpected argument(s): ", paste(unexpected, collapse = ", "))
    }

    # Check for missing required arguments
    missing <- setdiff(required, names(args))
    if (length(missing) > 0) {
        stop(prefix, "Missing required argument(s): ", paste(missing, collapse = ", "))
    }

    # Assign each required argument to the environment
    for (v in required) {
        assign(v, args[[v]], envir = envir)
    }
    invisible(NULL)
}




`%||%` = function(a, b) if (!is.null(a)) a else b

add_metadata = function(
    meta_df,
    spec
) {
    for (new_col in names(spec)) {
        s = spec[[new_col]]
        cols = s$source_columns %||% s$source_column
        rules = s$rules
        levels = s$levels %||% NULL

        if (length(cols) == 1) {
            # Single column mapping
            meta_df[[new_col]] = unname(rules[as.character(meta_df[[cols]])])
        } else {
            # Multiple columns mapping: concatenate keys
            keys = apply(meta_df[, cols, drop = FALSE], 1, function(x) paste(x, collapse = ","))
            meta_df[[new_col]] = unname(rules[keys])
        }

        # Convert to factor if levels are specified
        if (!is.null(levels)) {
            meta_df[[new_col]] = factor(meta_df[[new_col]], levels = levels)
        }
    }
    return(meta_df)
}




load_table = function(
    file,
    sep = NULL
) {

    if (file == "") return(NULL)

    ext = tools::file_ext(file)

    if (is.null(sep)) {
        sep = switch(
            ext,
            csv = ",",
            tsv = "\t",
            txt = "\t",
            stop("Unsupported file extension")
        )
    }

    message(paste("Loading:", file))

    tbl = read.table(
        file,
        sep = sep,
        header = TRUE
    )

    return(tbl)
}
