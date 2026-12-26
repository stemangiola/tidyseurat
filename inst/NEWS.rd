\name{NEWS}
\title{News for Package \pkg{tidyseurat}}

\section{Changes in version 0.8.12}{
\itemize{
    \item Fixed the plotly tests, which failed with jsonlite 2.1.0. Package functions are unchanged.
}}

\section{Changes in version 0.8.11}{
\itemize{
    \item Removed use of \code{purrr::when()}, which is defunct in purrr 1.3.0.
}}

\section{Changes in version 0.8.10}{
\itemize{
    \item Replace defunct \code{purrr::when()} with base \code{if}/\code{else} across dplyr, tidyr, tibble, and utility methods (purrr 1.0.0+).
}}

\section{Changes in version 0.8.9}{
\itemize{
    \item CRAN fix: \code{add_count()} now uses \code{count(..., .add = TRUE)} instead of \code{dplyr::add_count()}, avoiding the defunct \code{.drop} argument (dplyr 1.0.0+).
}}

\section{Changes in version 0.8.8}{
\itemize{
    \item Removed deprecated \code{.drop} argument from \code{add_count.Seurat()} to align with dplyr's API changes
    \item Added generic methods for \code{add_count()} including a default method
}}

\section{Changes in version 0.5.1, Development}{
\itemize{
    \item Change default shape parameter in join_features() and join_transcripts() from "long" to "wide", resulting in a return type of Seurat by default
    \item Update documentation and tests accordingly
}}

\section{Changes in version 0.5.0, CRAN Release}{
\itemize{
    \item Rely of ttservice package for shared function with tidySingleCellExperiment to avoid clash
    \item Use .cell for cell column name to avoid errors when cell column is defined by the user
}}
