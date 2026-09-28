#' Print the epiDELO octopus
#'
#' Prints the epiDELO octopus to the console.
#'
#' @return Invisibly returns NULL.
#'
#' @export
print_octopus <- function() {
	
	file <- system.file(
		"octopus.txt",
		package = "epiDELOtools"
	)
	
	cat(
		readLines(file, encoding = "UTF-8"),
		sep = "\n"
	)
	
	cat("\n")
	
	invisible(NULL)
}


.onAttach <- function(libname, pkgname) {
	
	if (interactive()) {
		
		file <- system.file(
			"octopus.txt",
			package = pkgname
		)
		
		octopus <- paste(
			readLines(file, encoding = "UTF-8"),
			collapse = "\n"
		)
		
		packageStartupMessage(octopus)
	}
}