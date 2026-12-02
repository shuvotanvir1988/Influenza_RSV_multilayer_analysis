#!/usr/bin/env Rscript

source(
    "runtime_test_logs/B2-B-III-A/verified_limma_functions.R"
)

model_names <- c(
    "IFN_alpha96",
    "IFN_gamma196",
    "IFN_PLATFORM_SPECIFIC"
)

score_columns <- c(
    IFN_alpha96="IFN_alpha96",
    IFN_gamma196="IFN_gamma196",
    IFN_PLATFORM_SPECIFIC="IFN_platform_specific"
)

score_fields <- c(
    IFN_alpha96="IFN_alpha96_score",
    IFN_gamma196="IFN_gamma196_score",
    IFN_PLATFORM_SPECIFIC="IFN_platform_specific_score"
)

audit <- list()

for (platform in c("GPL10558", "GPL6884")) {

    cat("\n=== PLATFORM:", platform, "===\n")

    ep <- inputs$path[
        inputs$platform == platform &
        inputs$source_role == "expression"
    ]

    dp <- inputs$path[
        inputs$platform == platform &
        inputs$source_role == "original_design"
    ]

    stopifnot(length(ep)==1, length(dp)==1)

    x <- read_tsv(file.path(root, ep))

    annotation <- x[, annotation_cols]

    stopifnot(!anyDuplicated(annotation$gene_symbol))

    rownames(x) <- x$gene_symbol

    y <- as.matrix(
        x[, !colnames(x) %in% annotation_cols]
    )

    mode(y) <- "numeric"

    original_design <- as.matrix(
        read_tsv(file.path(root, dp))[, -1]
    )

    stopifnot(
        ncol(y) == nrow(original_design),
        qr(original_design)$rank == ncol(original_design)
    )

    score_rows <- scores[scores$platform == platform, ]

    stopifnot(
        !anyDuplicated(score_rows$expression_sample_id)
    )

    score_rows <- score_rows[
        match(colnames(y), score_rows$expression_sample_id),
    ]

    stopifnot(
        identical(
            colnames(y),
            score_rows$expression_sample_id
        )
    )

    for (model in model_names) {

        cat("\nMODEL:", model, "\n")

        row <- augmented[
            augmented$platform == platform &
            augmented$model == model,
        ]

        stopifnot(nrow(row)==1)

        a <- read_tsv(file.path(root, row$path))

        stopifnot(
            identical(
                a$expression_sample_id,
                colnames(y)
            )
        )

        score_col <- unname(score_columns[model])
        score_field <- unname(score_fields[model])

        expected <- c(
            colnames(original_design),
            score_col
        )

        stopifnot(
            all(expected %in% colnames(a)),
            score_field %in% colnames(score_rows)
        )

        design <- as.matrix(a[, expected])

        stopifnot(
            all(is.finite(design)),
            max(abs(
                design[, colnames(original_design),
                       drop=FALSE] -
                original_design
            )) <= 1e-12,
            max(abs(
                design[, score_col] -
                score_rows[[score_field]]
            )) <= 1e-8,
            qr(design)$rank == ncol(design)
        )

        fit <- fit_model(y, design, platform)

        ss <- specs[specs$platform == platform, ]

        for (i in seq_len(nrow(ss))) {

            s <- ss[i, ]

            result <- extract_results(
                fit, s$coefficient, annotation
            )

            stopifnot(
                nrow(result)==nrow(y),
                !anyDuplicated(key(result)),
                isTRUE(all.equal(
                    p.adjust(result$P.Value, method="BH"),
                    result$adj.P.Val,
                    tolerance=1e-10
                ))
            )

            filename <- paste0(
                s$contrast, "_", model, ".tsv"
            )

            write_tsv(result, filename)

            audit[[length(audit)+1]] <- data.frame(
                platform=platform,
                model=model,
                contrast=s$contrast,
                genes=nrow(result),
                samples=nrow(design),
                coefficients=ncol(design),
                rank=qr(design)$rank,
                residual_df=nrow(design)-qr(design)$rank,
                FDR05=sum(
                    result$adj.P.Val < 0.05,
                    na.rm=TRUE
                ),
                missing_p=sum(is.na(result$P.Value)),
                BH_verified=TRUE,
                file=filename
            )

            cat(
                s$contrast,
                "genes:", nrow(result),
                "FDR05:", sum(
                    result$adj.P.Val < 0.05,
                    na.rm=TRUE
                ),
                "\n"
            )
        }
    }
}

audit <- do.call(rbind, audit)

stopifnot(
    nrow(audit)==12,
    sum(audit$genes)==323238,
    all(audit$BH_verified),
    all(audit$rank==audit$coefficients)
)

write_tsv(audit, "SENSITIVITY_MODEL_AUDIT.tsv")

capture.output(
    sessionInfo(),
    file=file.path(out, "R_SESSION_INFO.txt")
)

cat("\nALTERNATIVE_IFN_MODELS=PASS\n")
