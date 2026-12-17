## make input for treemix
library(data.table)

a1f <- list.files(pattern = "^ad1_fff_o_lycpool_chrom[0-9]+\\.filtered\\.txt$")
a2f <- gsub("^ad1", "ad2", a1f)
N <- length(a1f)
stopifnot(N == 23, all(file.exists(a2f)))

ids <- read.table("IDs.txt", header = FALSE)
idx <- sub("Lyc-", "", ids[, 1])
chrom <- sub("^ad1_fff_o_lycpool_chrom([0-9]+)\\.filtered\\.txt$", "\\1", a1f)

## populations to keep (names as in IDs.txt after stripping "Lyc-")
pops <- c("MEN12", "SBW18", "LOTIS", "SHC11", "SIN10", "LS19", "YG20")   # <-- edit; keep MEN12 for -root
stopifnot(all(pops %in% idx))
keep <- match(pops, idx)
cat("keeping:", idx[keep], "\n")

for (i in 1:N) {
        cat(i, chrom[i], "\n")
        a1 <- as.matrix(fread(a1f[i], header = FALSE))
        a2 <- as.matrix(fread(a2f[i], header = FALSE))
        stopifnot(ncol(a1) == length(idx), identical(dim(a1), dim(a2)))
        L <- dim(a1)[1]
        J <- dim(a1)[2]
        ## combine
        PaMat <- matrix(paste(a1, a2, sep = ","), nrow = L, ncol = J, byrow = FALSE)
        colnames(PaMat) <- idx
        ## drop SNPs that are invariant (or have no reads) across the kept populations
        s1 <- rowSums(a1[, keep, drop = FALSE]); s2 <- rowSums(a2[, keep, drop = FALSE])
        poly <- s1 > 0 & s2 > 0
        cat("  SNPs kept:", sum(poly), "of", L, "\n")
        out <- gzfile(paste0("treemix_in_ch", chrom[i], ".gz"), "w")
        write.table(PaMat[poly, keep], out, quote = FALSE, row.names = FALSE)
        close(out)
}
