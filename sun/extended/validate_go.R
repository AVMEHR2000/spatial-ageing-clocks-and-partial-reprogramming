# Run from the sun/extended directory after ontology.py. Base R 4.3.3, no contributed packages.
# Recalculate one-sided Fisher probabilities and compare numerical filtering to
# the formatted column comparison in the original GO analysis.
source_dir <- "results"
read_result <- function(name) {
    read.csv(file.path(source_dir, paste0(name, ".csv")), colClasses="character",
             stringsAsFactors=FALSE, na.strings=NULL)
}
save_result <- function(x, name) {
    write.csv(x, file.path(source_dir, paste0(name, ".csv")), row.names=FALSE)
}
families <- read_result("go_families")
candidates <- read_result("go_recalculated")
summaries <- list()
differences <- list()
for (number in c(8,9,11,13)) {
    ref <- read_result(paste0("go_table",number))
    for (name in unique(families$sheet[families$table==number])) {
        counts <- subset(families, table==number & sheet==name)
        keep <- subset(candidates, table==number & sheet==name)
        published <- subset(ref, sheet==name)
        N <- as.integer(counts$background)
        m <- as.integer(counts$selected)
        q <- phyper(as.integer(counts$significant)-1L,m,N-m,as.integer(counts$annotated),lower.tail=FALSE)
        pv <- sort(rep(q,as.integer(counts$multiplicity)))
        # The authors retained the first 500 rows in Tables 9 and 11.
        if (number %in% c(9,11)) pv <- head(pv,500)
        stopifnot(tail(pv,1)>.05)
        # Match topGO 2.54.0 GenTable formatting on the complete displayed vector.
        txt <- format.pval(pv,digits=2,eps=1e-30)
        stopifnot(is.character(txt))
        numeric_pass <- pv < .05
        text_pass <- txt < .05
        stopifnot(!any(text_pass & !numeric_pass))
        keep <- keep[order(as.numeric(keep$p)),]
        stopifnot(nrow(keep)==sum(numeric_pass),
                  max(abs(as.numeric(keep$p)-pv[numeric_pass]))<1e-11)
        # Ties share exactly the same formatted value and decision.
        keep$rendered <- txt[numeric_pass]
        keep$formatted_pass <- text_pass[numeric_pass]
        displayed <- keep[keep$formatted_pass,]
        ids_match <- setequal(published$term_id,displayed$term_id)
        values_match <- sum(displayed$rendered==published$published_p[match(displayed$term_id,published$term_id)],na.rm=TRUE)
        key <- paste(number,name)
        summaries[[key]] <- data.frame(table=number,sheet=name,numeric_rows=sum(numeric_pass),
            formatted_rows=sum(text_pass),published_rows=nrow(published),identical_term_set=ids_match,
            printed_values_matching=values_match)
        if (any(!keep$formatted_pass)) {
            differences[[key]] <- keep[!keep$formatted_pass,c("table","sheet","term_id","term","p","rendered","formatted_pass","genes")]
        }
    }
}
audit <- do.call(rbind,summaries)
omitted <- do.call(rbind,differences)
save_result(audit,"go_filter")
save_result(omitted,"go_filter_differences")
print(R.version.string)
print(Sys.getlocale("LC_COLLATE"))
print(colSums(audit[,c("numeric_rows","formatted_rows","published_rows","printed_values_matching")]))
print(table(audit$identical_term_set))
