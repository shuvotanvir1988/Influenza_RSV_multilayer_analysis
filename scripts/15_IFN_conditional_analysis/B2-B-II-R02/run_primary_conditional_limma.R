#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(limma))

root <- normalizePath(getwd())

out <- file.path(root, "runtime_test_logs/B2-B-II")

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

models <- list()
replay_audit <- list()

cat("\n=== ORIGINAL MODEL REPLAY ===\n")

for (platform in c("GPL10558", "GPL6884")) {

    expression_path <- inputs$path[
        inputs$platform == platform &
        inputs$source_role == "expression"
    ]

    design_path <- inputs$path[
        inputs$platform == platform &
        inputs$source_role == "original_design"
    ]

    stopifnot(
        length(expression_path) == 1,
        length(design_path) == 1
    )

    x <- read_tsv(file.path(root, expression_path))

    annotation <- x[, annotation_cols]

    stopifnot(!anyDuplicated(annotation$gene_symbol))

    rownames(x) <- x$gene_symbol

    y <- as.matrix(
        x[, !colnames(x) %in% annotation_cols]
    )

    mode(y) <- "numeric"

    m <- mapping[mapping$platform_id == platform, ]

    stopifnot(!anyDuplicated(m$expression_sample_id))

    m <- m[match(colnames(y), m$expression_sample_id), ]

    stopifnot(
        identical(
            colnames(y),
            m$expression_sample_id
        )
    )

    if (platform == "GPL10558") {

        keep <- m$harmonized_group %in%
            c("Healthy control", "RSV acute")

        y <- y[, keep, drop=FALSE]
        m <- m[keep, ]

        group <- factor(
            m$harmonized_group,
            levels=c("Healthy control", "RSV acute")
        )

        original_design <- model.matrix(~0+group)

        colnames(original_design) <- c(
            "Healthy_control", "RSV_acute"
        )

        stopifnot(
            nrow(y) == 31426,
            ncol(y) == 36
        )

    } else {

        group <- factor(
            m$harmonized_group,
            levels=c(
                "Healthy control",
                "RSV acute",
                "Influenza A acute",
                "HRV acute",
                "RSV recovery"
            )
        )

        age <- as.numeric(m$age_months_harmonized)

        sex <- factor(
            m$sex_standardized,
            levels=c("Female", "Male")
        )

        stopifnot(!anyNA(age), !anyNA(sex))

        original_design <- model.matrix(
            ~0+group+age+sex
        )

        colnames(original_design) <- c(
            "Healthy_control",
            "RSV_acute",
            "Influenza_A_acute",
            "HRV_acute",
            "RSV_recovery",
            "age_months",
            "sex_Male"
        )

        stopifnot(
            nrow(y) == 25440,
            ncol(y) == 205
        )
    }

    saved_design <- as.matrix(
        read_tsv(file.path(root, design_path))[, -1]
    )

    stopifnot(
        identical(
            colnames(saved_design),
            colnames(original_design)
        ),
        identical(
            dim(saved_design),
            dim(original_design)
        ),
        all(is.finite(saved_design)),
        all(is.finite(original_design)),
        max(abs(
            saved_design - original_design
        )) <= 1e-12
    )

    cat(platform, "original design reconstruction: PASS\n")

    fit <- fit_model(y, original_design, platform)

    platform_specs <- specs[specs$platform == platform, ]

    for (i in seq_len(nrow(platform_specs))) {

        s <- platform_specs[i, ]

        replay <- extract_results(
            fit, s$coefficient, annotation
        )

        reference <- read_tsv(file.path(
            de, "tables", s$original_file
        ))

        stopifnot(
            !anyDuplicated(key(reference)),
            !anyDuplicated(key(replay)),
            nrow(reference) == nrow(replay),
            setequal(key(reference), key(replay))
        )

        replay <- replay[
            match(key(reference), key(replay)), ]

        stopifnot(identical(key(reference), key(replay)))

        for (field in c(
            "logFC", "AveExpr", "t",
            "P.Value", "adj.P.Val", "B"
        )) {

            check <- numeric_match(
                reference[[field]],
                replay[[field]]
            )

            replay_audit[[length(replay_audit)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=s$contrast,
                    field=field,
                    genes=nrow(reference),
                    check
                )
        }

        stopifnot(
            identical(
                reference$adj.P.Val < 0.05,
                replay$adj.P.Val < 0.05
            ),
            identical(
                sign(reference$logFC),
                sign(replay$logFC)
            )
        )

        write_tsv(
            replay,
            paste0(s$contrast, "_ORIGINAL_REPLAY.tsv")
        )

        cat(
            s$contrast,
            "replayed genes:", nrow(replay),
            "FDR05:", sum(replay$adj.P.Val < 0.05,
                         na.rm=TRUE),
            "\n"
        )
    }

    models[[platform]] <- list(
        y=y,
        annotation=annotation,
        design=original_design
    )
}

audit <- do.call(rbind, replay_audit)

write_tsv(audit, "ORIGINAL_REPLAY_NUMERIC_AUDIT.tsv")

stopifnot(
    nrow(audit) == 24,
    sum(audit$discrepancies) == 0
)

cat("\nALL FOUR ORIGINAL CONTRASTS: PASS\n")

writeLines(
    "ORIGINAL_REPLAY_PASS",
    file.path(out, "ORIGINAL_REPLAY_PASS.txt")
)

# No conditional fitting occurs before this gate.

cat("\n=== PRIMARY IFN220 CONDITIONAL MODELS ===\n")

conditional_audit <- list()

for (platform in names(models)) {

    model <- models[[platform]]

    row <- augmented[
        augmented$platform == platform &
        augmented$model == "IFN220", ]

    stopifnot(nrow(row) == 1)

    a <- read_tsv(file.path(root, row$path))

    stopifnot(
        identical(
            a$expression_sample_id,
            colnames(model$y)
        )
    )

    expected_columns <- c(
        colnames(model$design), "IFN220"
    )

    stopifnot(all(expected_columns %in% colnames(a)))

    design <- as.matrix(a[, expected_columns])

    stopifnot(
        identical(
            dim(design[, colnames(model$design), drop=FALSE]),
            dim(model$design)
        ),
        identical(
            colnames(design[, colnames(model$design), drop=FALSE]),
            colnames(model$design)
        ),
        all(is.finite(design)),
        all(is.finite(model$design)),
        max(abs(
            design[, colnames(model$design), drop=FALSE] -
            model$design
        )) <= 1e-12
    )

    score_rows <- scores[scores$platform == platform, ]

    score_rows <- score_rows[
        match(
            colnames(model$y),
            score_rows$expression_sample_id
        ), ]

    stopifnot(
        !anyNA(score_rows$expression_sample_id),
        max(abs(
            design[, "IFN220"] -
            score_rows$IFN220_reconstructed
        )) < 1e-8,
        qr(design)$rank == ncol(design)
    )

    fit <- fit_model(model$y, design, platform)

    platform_specs <- specs[specs$platform == platform, ]

    for (i in seq_len(nrow(platform_specs))) {

        s <- platform_specs[i, ]

        result <- extract_results(
            fit,
            s$coefficient,
            model$annotation
        )

        stopifnot(
            nrow(result) == nrow(model$y),
            !anyDuplicated(key(result))
        )

        bh <- p.adjust(result$P.Value, method="BH")

        stopifnot(isTRUE(all.equal(
            bh,
            result$adj.P.Val,
            tolerance=1e-10
        )))

        write_tsv(
            result,
            paste0(s$contrast, "_IFN220_CONDITIONAL.tsv")
        )

        conditional_audit[[
            length(conditional_audit)+1
        ]] <- data.frame(
            platform=platform,
            contrast=s$contrast,
            genes=nrow(result),
            samples=nrow(design),
            coefficients=ncol(design),
            rank=qr(design)$rank,
            FDR05=sum(result$adj.P.Val < 0.05,
                      na.rm=TRUE),
            missing_p=sum(is.na(result$P.Value)),
            BH_verified=TRUE
        )

        cat(
            s$contrast,
            "genes:", nrow(result),
            "FDR05:", sum(result$adj.P.Val < 0.05,
                         na.rm=TRUE),
            "\n"
        )
    }
}

write_tsv(
    do.call(rbind, conditional_audit),
    "PRIMARY_CONDITIONAL_MODEL_AUDIT.tsv"
)

capture.output(
    sessionInfo(),
    file=file.path(out, "R_SESSION_INFO.txt")
)

cat("\nPRIMARY_IFN220_CONDITIONAL_MODELS=PASS\n")
