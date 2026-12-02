#!/usr/bin/env Rscript

source(
    "runtime_test_logs/B2-B-III-B/verified_limma_functions.R"
)

primary <- file.path(
    root, "runtime_test_logs/B2-B-II"
)

b1 <- file.path(
    root,
    "logs/session44/B1-FREEZE",
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

features <- read_tsv(file.path(
    b1, "FROZEN_IFN220_PLATFORM_FEATURES.tsv"
))

standardize <- function(x) {
    stopifnot(
        all(is.finite(x)),
        sd(x)>0
    )
    as.numeric((x-mean(x))/sd(x))
}

score_audit <- list()
feature_audit <- list()
model_audit <- list()
replay_audit <- list()
alias_audit <- list()

for (platform in c("GPL10558","GPL6884")) {

    cat("\n=== PLATFORM:", platform, "===\n")

    ep <- inputs$path[
        inputs$platform==platform &
        inputs$source_role=="expression"
    ]

    dp <- inputs$path[
        inputs$platform==platform &
        inputs$source_role=="original_design"
    ]

    stopifnot(length(ep)==1,length(dp)==1)

    x <- read_tsv(file.path(root,ep))

    annotation <- x[,annotation_cols]

    stopifnot(
        !anyDuplicated(annotation$gene_symbol),
        !anyDuplicated(key(annotation))
    )

    y <- as.matrix(
        x[,!colnames(x)%in%annotation_cols]
    )

    mode(y) <- "numeric"
    rownames(y) <- annotation$gene_symbol

    stopifnot(all(is.finite(y)))

    original_design <- as.matrix(
        read_tsv(file.path(root,dp))[, -1]
    )

    ar <- augmented[
        augmented$platform==platform &
        augmented$model=="IFN220",
    ]

    stopifnot(nrow(ar)==1)

    a <- read_tsv(file.path(root,ar$path))

    stopifnot(
        identical(
            a$expression_sample_id,
            colnames(y)
        )
    )

    design <- as.matrix(a[,c(
        colnames(original_design),"IFN220"
    )])

    stopifnot(
        max(abs(
            design[,colnames(original_design),drop=FALSE] -
            original_design
        ))<=1e-12,
        qr(design)$rank==ncol(design)
    )

    # ----------------------------------------------
    # Exact frozen feature matching
    # ----------------------------------------------

    f <- features[features$platform==platform,]

    stopifnot(nrow(f)==220)

    feature_key <- paste(
        f$gene_symbol,
        f$entrez_id,
        f$probe_id,
        sep="|"
    )

    idx <- match(feature_key,key(annotation))

    stopifnot(
        !anyNA(idx),
        !anyDuplicated(idx),
        length(idx)==220
    )

    # Audit additional expression features sharing
    # reference Entrez identifiers.

    alias_idx <- which(
        as.character(annotation$entrez_gene_id) %in%
        as.character(f$entrez_id) &
        !seq_len(nrow(annotation)) %in% idx
    )

    if (length(alias_idx)>0) {
        alias_audit[[length(alias_audit)+1]] <-
            data.frame(
                platform=platform,
                annotation[alias_idx,,drop=FALSE]
            )
    }

    z <- t(apply(
        y[idx,,drop=FALSE],
        1,standardize
    ))

    stopifnot(
        nrow(z)==220,
        max(abs(rowMeans(z)))<=1e-10,
        max(abs(apply(z,1,sd)-1))<=1e-10
    )

    reconstructed <- standardize(colMeans(z))

    score_rows <- scores[
        scores$platform==platform,
    ]

    score_rows <- score_rows[
        match(
            colnames(y),
            score_rows$expression_sample_id
        ),
    ]

    stopifnot(
        identical(
            score_rows$expression_sample_id,
            colnames(y)
        )
    )

    frozen_difference <- max(abs(
        reconstructed-score_rows$IFN220_frozen
    ))

    design_difference <- max(abs(
        reconstructed-design[,"IFN220"]
    ))

    stopifnot(
        frozen_difference<=1e-8,
        design_difference<=1e-8
    )

    score_audit[[length(score_audit)+1]] <-
        data.frame(
            platform=platform,
            samples=ncol(y),
            reference_features=220,
            max_frozen_difference=frozen_difference,
            max_design_difference=design_difference,
            additional_same_entrez_features=length(alias_idx),
            correlation=cor(
                reconstructed,design[,"IFN220"]
            )
        )

    cat("Frozen IFN220 reconstruction: PASS\n")
    cat("Maximum difference:",frozen_difference,"\n")

    # ----------------------------------------------
    # Fit standard unmoderated conditional model
    # ----------------------------------------------

    cm <- make_contrasts(platform,design)

    base <- contrasts.fit(
        lmFit(y,design),cm
    )

    stopifnot(
        all(is.finite(base$coefficients)),
        all(is.finite(base$stdev.unscaled)),
        all(is.finite(base$sigma)),
        all(base$sigma>0),
        all(base$df.residual==
            nrow(design)-ncol(design))
    )

    ss <- specs[specs$platform==platform,]

    # Verify standard-model statistics before any
    # reference-feature replacement.

    for (i in seq_len(nrow(ss))) {

        s <- ss[i,]

        standard_fit <- eBayes(
            base[,s$coefficient],
            trend=FALSE,
            robust=FALSE
        )

        observed <- extract_results(
            standard_fit,s$coefficient,annotation
        )

        expected <- read_tsv(file.path(
            primary,
            paste0(
                s$contrast,
                "_IFN220_CONDITIONAL.tsv"
            )
        ))

        expected <- expected[
            match(key(observed),key(expected)),
        ]

        stopifnot(
            identical(key(observed),key(expected))
        )

        for (metric in c(
            "logFC","AveExpr","t",
            "P.Value","adj.P.Val","B"
        )) {

            comparison <- numeric_match(
                observed[[metric]],
                expected[[metric]]
            )

            stopifnot(comparison$discrepancies==0)

            replay_audit[[length(replay_audit)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=s$contrast,
                    metric=metric,
                    comparison
                )
        }

        stopifnot(
            identical(
                observed$adj.P.Val<0.05,
                expected$adj.P.Val<0.05
            ),
            identical(
                sign(observed$logFC),
                sign(expected$logFC)
            )
        )
    }

    cat("Primary IFN220 baseline replay: PASS\n")

    # ----------------------------------------------
    # Gene-specific exclusion models
    # ----------------------------------------------

    combined <- base

    total_z <- colSums(z)

    for (j in seq_len(220)) {

        k <- idx[j]

        exclusion_score <- standardize(
            (total_z-z[j,])/219
        )

        # Independently verify the subtraction method.

        explicit_score <- standardize(
            colMeans(z[-j,,drop=FALSE])
        )

        stopifnot(
            max(abs(
                exclusion_score-explicit_score
            ))<=1e-10
        )

        d <- design
        d[,"IFN220"] <- exclusion_score

        stopifnot(
            qr(d)$rank==ncol(d),
            all(is.finite(d))
        )

        individual <- contrasts.fit(
            lmFit(y[k,,drop=FALSE],d),
            make_contrasts(platform,d)
        )

        stopifnot(
            identical(
                colnames(individual$coefficients),
                colnames(base$coefficients)
            ),
            all(is.finite(individual$coefficients)),
            all(is.finite(individual$stdev.unscaled)),
            all(individual$stdev.unscaled>0),
            is.finite(individual$sigma),
            individual$sigma>0,
            individual$df.residual==
                base$df.residual[k]
        )

        combined$coefficients[k,] <-
            individual$coefficients[1,]

        combined$stdev.unscaled[k,] <-
            individual$stdev.unscaled[1,]

        combined$sigma[k] <-
            individual$sigma[1]

        combined$df.residual[k] <-
            individual$df.residual[1]

        feature_audit[[length(feature_audit)+1]] <-
            data.frame(
                platform=platform,
                gene_symbol=f$gene_symbol[j],
                entrez_id=f$entrez_id[j],
                probe_id=f$probe_id[j],
                remaining_reference_features=219,
                rank=qr(d)$rank,
                coefficients=ncol(d),
                residual_df=individual$df.residual[1],
                score_correlation=cor(
                    exclusion_score,design[,"IFN220"]
                ),
                maximum_score_difference=max(abs(
                    exclusion_score-design[,"IFN220"]
                )),
                explicit_exclusion_verified=TRUE
            )
    }

    nonreference <- setdiff(
        seq_len(nrow(y)),idx
    )

    stopifnot(
        identical(
            combined$coefficients[nonreference,,drop=FALSE],
            base$coefficients[nonreference,,drop=FALSE]
        ),
        identical(
            combined$stdev.unscaled[nonreference,,drop=FALSE],
            base$stdev.unscaled[nonreference,,drop=FALSE]
        ),
        identical(
            combined$sigma[nonreference],
            base$sigma[nonreference]
        ),
        identical(
            combined$df.residual[nonreference],
            base$df.residual[nonreference]
        )
    )

    cat("220 gene-specific exclusion fits: PASS\n")
    cat("Nonreference unmoderated statistics: unchanged\n")

    # ----------------------------------------------
    # Moderate separately for each contrast.
    #
    # Do not interpret a joint moderated F statistic
    # from the heterogeneous gene-specific designs.
    # ----------------------------------------------

    for (i in seq_len(nrow(ss))) {

        s <- ss[i,]

        fit <- eBayes(
            combined[,s$coefficient],
            trend=FALSE,
            robust=FALSE
        )

        result <- extract_results(
            fit,s$coefficient,annotation
        )

        stopifnot(
            nrow(result)==nrow(y),
            !anyDuplicated(key(result)),
            all(is.finite(result$P.Value)),
            all(is.finite(result$adj.P.Val)),
            isTRUE(all.equal(
                p.adjust(result$P.Value,"BH"),
                result$adj.P.Val,
                tolerance=1e-10
            ))
        )

        result$reference_feature_excluded <-
            key(result)%in%feature_key

        stopifnot(
            sum(result$reference_feature_excluded)==220
        )

        filename <- paste0(
            s$contrast,
            "_IFN219_SELF_EXCLUSION.tsv"
        )

        write_tsv(result,filename)

        model_audit[[length(model_audit)+1]] <-
            data.frame(
                platform=platform,
                contrast=s$contrast,
                genes=nrow(result),
                exclusion_features=220,
                nonreference_features=nrow(result)-220,
                FDR05=sum(result$adj.P.Val<0.05),
                residual_df=nrow(design)-ncol(design),
                prior_df=fit$df.prior,
                prior_variance=fit$s2.prior,
                BH_verified=TRUE,
                file=filename
            )

        cat(
            s$contrast,
            "genes:",nrow(result),
            "FDR05:",sum(result$adj.P.Val<0.05),
            "\n"
        )
    }
}

score_audit <- do.call(rbind,score_audit)
feature_audit <- do.call(rbind,feature_audit)
model_audit <- do.call(rbind,model_audit)
replay_audit <- do.call(rbind,replay_audit)

stopifnot(
    nrow(score_audit)==2,
    nrow(feature_audit)==440,
    nrow(model_audit)==4,
    nrow(replay_audit)==24,
    sum(model_audit$genes)==107746,
    sum(model_audit$exclusion_features)==880,
    all(replay_audit$discrepancies==0),
    all(model_audit$BH_verified)
)

write_tsv(score_audit,"SCORE_RECONSTRUCTION_AUDIT.tsv")
write_tsv(feature_audit,"GENE_SPECIFIC_EXCLUSION_AUDIT.tsv")
write_tsv(model_audit,"SELF_EXCLUSION_MODEL_AUDIT.tsv")
write_tsv(replay_audit,"PRIMARY_REPLAY_AUDIT.tsv")

aliases <- if (length(alias_audit)>0) {
    do.call(rbind,alias_audit)
} else {
    data.frame(
        platform=character(),
        gene_symbol=character(),
        entrez_gene_id=character(),
        probe_id=character()
    )
}

write_tsv(
    aliases,
    "ADDITIONAL_SAME_ENTREZ_FEATURES.tsv"
)

capture.output(
    sessionInfo(),
    file=file.path(out,"R_SESSION_INFO.txt")
)

cat("\n=== SCORE RECONSTRUCTION ===\n")
print(score_audit)

cat("\n=== SELF-EXCLUSION MODEL AUDIT ===\n")
print(model_audit)

cat("\nSELF_INCLUSION_MODELS=PASS\n")
