#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(limma))

root <- normalizePath(getwd())

out <- file.path(root, "runtime_test_logs/B2-B-III-B")

de <- file.path(
    root,
    "results/DS001_GSE38900/differential_expression"
)

stopifnot(
    as.character(getRversion()) == "4.4.3",
    as.character(packageVersion("limma")) == "3.62.1"
)

read_tsv <- function(path) {
    read.delim(
        path,
        stringsAsFactors=FALSE,
        check.names=FALSE
    )
}

write_tsv <- function(x, name) {
    write.table(
        x,
        file.path(out, name),
        sep="\t",
        quote=FALSE,
        row.names=FALSE,
        na="NA"
    )
}

mapping <- read_tsv(file.path(
    de, "tables",
    "DS001_GSE38900_expression_metadata_sample_mapping.tsv"
))

inputs <- read_tsv(file.path(
    root, "runtime_test_logs/B2-B-I",
    "CANONICAL_ORIGINAL_MODEL_INPUTS.tsv"
))

augmented <- read_tsv(file.path(
    root, "runtime_test_logs/B2-B-I",
    "CONDITIONAL_DESIGN_INPUT_REGISTRY.tsv"
))

scores <- read_tsv(file.path(
    root, "runtime_test_logs/B2-A-06B-R02",
    "VERIFIED_241_SAMPLE_IFN_SCORES.tsv"
))

specs <- data.frame(
    platform=c(
        "GPL10558",
        "GPL6884",
        "GPL6884",
        "GPL6884"
    ),
    contrast=c(
        "rsv10558",
        "rsv6884",
        "flu",
        "flu_vs_rsv"
    ),
    coefficient=c(
        "RSV_acute_vs_control",
        "RSV_acute_vs_control",
        "Influenza_A_vs_control",
        "Influenza_A_vs_RSV_acute"
    ),
    original_file=c(
        "GPL10558_RSV_acute_vs_control_full_DE.tsv",
        "GPL6884_RSV_acute_vs_control_full_DE.tsv",
        "GPL6884_InfluenzaA_vs_control_full_DE.tsv",
        "GPL6884_InfluenzaA_vs_RSVacute_full_DE.tsv"
    ),
    stringsAsFactors=FALSE
)

write_tsv(specs, "CONTRAST_REGISTRY.tsv")

annotation_cols <- c(
    "gene_symbol", "entrez_gene_id", "probe_id"
)

make_contrasts <- function(platform, design) {
    if (platform == "GPL10558") {
        makeContrasts(
            RSV_acute_vs_control =
                RSV_acute - Healthy_control,
            levels=design
        )
    } else {
        makeContrasts(
            RSV_acute_vs_control =
                RSV_acute - Healthy_control,
            Influenza_A_vs_control =
                Influenza_A_acute - Healthy_control,
            Influenza_A_vs_RSV_acute =
                Influenza_A_acute - RSV_acute,
            levels=design
        )
    }
}

fit_model <- function(y, design, platform) {

    stopifnot(
        ncol(y) == nrow(design),
        qr(design)$rank == ncol(design)
    )

    fit <- lmFit(y, design)

    fit <- contrasts.fit(
        fit,
        make_contrasts(platform, design)
    )

    eBayes(
        fit,
        trend=FALSE,
        robust=FALSE
    )
}

extract_results <- function(fit, coef, annotation) {

    tt <- topTable(
        fit,
        coef=coef,
        number=Inf,
        adjust.method="BH",
        sort.by="P"
    )

    tt$gene_symbol <- rownames(tt)

    tt <- merge(
        tt, annotation,
        by="gene_symbol",
        all.x=TRUE,
        sort=FALSE
    )

    tt[, c(
        annotation_cols,
        "logFC", "AveExpr", "t",
        "P.Value", "adj.P.Val", "B"
    )]
}

key <- function(x) {
    paste(
        x$gene_symbol,
        x$entrez_gene_id,
        x$probe_id,
        sep="|"
    )
}

numeric_match <- function(a, b) {

    stopifnot(
        length(a) == length(b),
        identical(is.na(a), is.na(b))
    )

    valid <- !is.na(a)

    a <- a[valid]
    b <- b[valid]

    stopifnot(all(is.finite(a)), all(is.finite(b)))

    d <- abs(a-b)

    data.frame(
        max_absolute_difference=max(c(0,d)),
        discrepancies=sum(
            d > 1e-8 + 1e-7*abs(a)
        )
    )
}

