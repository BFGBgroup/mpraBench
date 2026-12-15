\name{mb_plot}
\alias{mb_plot}
\alias{mb_plot_all}
\alias{plot.mb_guide}
\title{Plot the diagnostics of the method guide}
\description{
\code{mb_plot()} draws one diagnostic plot from the output of \code{mb_guide()}: one call, one plot. With a file name the
plot is saved, the full path is printed, and the plot is also drawn on screen in an interactive session.
\code{mb_plot_all()} saves every plot that applies to the result as files in one directory and draws nothing on screen.
}
\usage{
mb_plot(g, which = c("null", "spike", "qq", "effect", "pvalue", "map", "coverage"),
        file = NULL, width = 5, height = 4.5, show = interactive())

mb_plot_all(g, dir = ".", prefix = "mb", format = c("png", "pdf"),
            show = FALSE, ...)

\method{plot}{mb_guide}(x, y = "null", ...)
}
\arguments{
\item{g, x}{output of \code{mb_guide()}.}
\item{which, y}{the plot type, see Details.}
\item{file}{optional output file (\code{.png} or \code{.pdf}). The plot is saved there, its full path is printed, and the
  plot is also drawn on screen if \code{show} is \code{TRUE}. If \code{NULL} the plot is only drawn on the current device.}
\item{width, height}{size of the saved file in inches.}
\item{show}{also draw on the current device (the Plots pane in RStudio) when the plot is saved. For \code{mb_plot()} the
  default is \code{TRUE} in an interactive session and \code{FALSE} under \code{Rscript}. For \code{mb_plot_all()} the default
  is \code{FALSE}; \code{TRUE} draws all plots one after another.}
\item{dir}{output directory, created if needed.}
\item{prefix}{file name prefix; the files are named \code{<prefix>_<type>.<format>}.}
\item{format}{\code{"png"} or \code{"pdf"}.}
\item{...}{passed to \code{mb_plot()}.}
}
\details{
The plot types are:
\describe{
\item{\code{"null"}}{QQ plot of the null P values of every method tried, with each method's fraction of null P < 0.05 (the
  null check passes at 6\% or less).}
\item{\code{"spike"}}{observed FDR and TPR at BH 0.1 on the spike-in data, before and after recalibration.}
\item{\code{"qq"}}{QQ plot of the real-data P values of the chosen method, raw and, if recalibrated, recalibrated.}
\item{\code{"effect"}}{allelic effect against significance on the real data, with the called variants marked (a P value
  histogram when the method gives no effect size).}
\item{\code{"pvalue"}}{P value histogram of the chosen method on the real data, with the same method on the null data overlaid.}
\item{\code{"map"}}{benchmark medians of every method in the data's branch (fraction of null P < 0.05 against TPR), with the
  recommended methods and the methods checked on these data marked.}
\item{\code{"coverage"}}{barcodes per variant and allele (barcode-level data, with the cut that picks the branch) or DNA
  counts per variant and allele (oligo-level data).}
}
To save and see the plots one by one, call \code{mb_plot()} once per plot type. \code{mb_plot_all()} only writes the files,
lists them and prints the \code{mb_plot()} call that shows one of them. If the plot window is too small for a plot, the file
is still saved and a message says which plot to draw again. \code{mb_plot_all()} skips the plots that the
result does not support, for example the spike-in plot without a spike-in check.
}
\value{
\code{mb_plot()} returns \code{g}, invisibly. \code{mb_plot_all()} returns a named character vector of the files written,
invisibly.
}
\examples{
\dontrun{
S <- mb_example_data("oligo")
g <- mb_guide(S, out_dir = "out/example")
mb_plot(g, "null")                  # only drawn on screen
mb_plot(g, "null", "null.png")      # saved to null.png and shown
mb_plot(g, "spike", "spike.png")    # the next plot: saved and shown
mb_plot_all(g, "plots", "oligo")    # all plots saved as plots/oligo_<type>.png, none drawn on screen
}
}
