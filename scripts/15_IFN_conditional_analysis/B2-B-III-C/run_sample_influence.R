#!/usr/bin/env Rscript

source(
    "runtime_test_logs/B2-B-III-C/verified_limma_functions.R"
)

primary <- file.path(
    root,"runtime_test_logs/B2-B-II"
)

arch <- read_tsv(file.path(
    root,
    "runtime_test_logs/B2-A-05",
    "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
))

stopifnot(
    nrow(arch)==170,
    !anyDuplicated(arch$frozen_gene_symbol)
)

records <- list()
genome_summary <- list()
model_audit <- list()
genome_stability <- list()
replay_audit <- list()

for (platform in c("GPL10558","GPL6884")) {

    cat("\n=== PLATFORM:",platform,"===\n")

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
        ),
        max(abs(
            score_rows$IFN220_frozen -
            design[,"IFN220"]
        ))<=1e-8
    )

    idx <- match(
        arch$frozen_gene_symbol,
        annotation$gene_symbol
    )

    stopifnot(!anyNA(idx),length(idx)==170)

    ss <- specs[specs$platform==platform,]

    baseline <- list()
    trackers <- list()

    # Reproduce full-cohort primary model first.

    full_fit <- fit_model(y,design,platform)

    for (i in seq_len(nrow(ss))) {

        s <- ss[i,]
        c <- s$contrast
        coef <- s$coefficient

        p <- read_tsv(file.path(
            primary,
            paste0(c,"_IFN220_CONDITIONAL.tsv")
        ))

        o <- read_tsv(file.path(
            primary,
            paste0(c,"_ORIGINAL_REPLAY.tsv")
        ))

        p <- p[match(key(annotation),key(p)),]
        o <- o[match(key(annotation),key(o)),]

        stopifnot(
            identical(key(annotation),key(p)),
            identical(key(annotation),key(o))
        )

        observed <- extract_results(
            full_fit,coef,annotation
        )

        observed <- observed[
            match(key(annotation),key(observed)),
        ]

        stopifnot(
            identical(key(observed),key(p))
        )

        for (metric in c(
            "logFC","AveExpr","t",
            "P.Value","adj.P.Val","B"
        )) {

            check <- numeric_match(
                observed[[metric]],
                p[[metric]]
            )

            stopifnot(check$discrepancies==0)

            replay_audit[[length(replay_audit)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=c,
                    metric=metric,
                    check
                )
        }

        stopifnot(
            identical(
                observed$adj.P.Val<0.05,
                p$adj.P.Val<0.05
            ),
            identical(
                sign(observed$logFC),
                sign(p$logFC)
            )
        )

        retained <- (
            o$adj.P.Val<0.05 &
            p$adj.P.Val<0.05 &
            sign(o$logFC)==sign(p$logFC) &
            o$logFC!=0 &
            p$logFC!=0
        )

        baseline[[c]] <- list(
            original=o,
            primary=p,
            retained=retained
        )

        trackers[[c]] <- list(
            direction_count=integer(nrow(y)),
            significance_count=integer(nrow(y)),
            minimum_logFC=rep(Inf,nrow(y)),
            maximum_logFC=rep(-Inf,nrow(y)),
            maximum_FDR=rep(0,nrow(y)),
            maximum_abs_change=rep(0,nrow(y))
        )
    }

    cat("Primary baseline replay: PASS\n")

    # ----------------------------------------------
    # Leave one sample out
    # ----------------------------------------------

    for (j in seq_len(ncol(y))) {

        keep <- seq_len(ncol(y))!=j

        d <- design[keep,,drop=FALSE]
        yy <- y[,keep,drop=FALSE]

        rank <- qr(d)$rank

        model_audit[[length(model_audit)+1]] <-
            data.frame(
                platform=platform,
                excluded_sample=colnames(y)[j],
                excluded_canonical_sample=
                    score_rows$canonical_sample_id[j],
                excluded_group=
                    score_rows$clinical_group[j],
                samples_remaining=nrow(d),
                coefficients=ncol(d),
                rank=rank,
                residual_df=nrow(d)-rank,
                full_rank=rank==ncol(d)
            )

        stopifnot(rank==ncol(d))

        fit <- fit_model(yy,d,platform)

        for (i in seq_len(nrow(ss))) {

            s <- ss[i,]
            c <- s$contrast
            coef <- s$coefficient

            b <- baseline[[c]]
            p <- b$primary
            o <- b$original

            # Full testing family, not only Frozen170.

            beta <- fit$coefficients[,coef]
            pv <- fit$p.value[,coef]
            q <- p.adjust(pv,method="BH")

            stopifnot(
                length(beta)==nrow(y),
                all(is.finite(beta)),
                all(is.finite(pv)),
                all(is.finite(q))
            )

            same_direction <- (
                sign(beta)==sign(p$logFC) &
                beta!=0 &
                p$logFC!=0
            )

            stable_significant <- (
                same_direction & q<0.05
            )

            original_retained <- (
                o$adj.P.Val<0.05 &
                q<0.05 &
                sign(beta)==sign(o$logFC) &
                beta!=0 &
                o$logFC!=0
            )

            tr <- trackers[[c]]

            tr$direction_count <-
                tr$direction_count +
                as.integer(same_direction)

            tr$significance_count <-
                tr$significance_count +
                as.integer(stable_significant)

            tr$minimum_logFC <- pmin(
                tr$minimum_logFC,beta
            )

            tr$maximum_logFC <- pmax(
                tr$maximum_logFC,beta
            )

            tr$maximum_FDR <- pmax(
                tr$maximum_FDR,q
            )

            tr$maximum_abs_change <- pmax(
                tr$maximum_abs_change,
                abs(beta-p$logFC)
            )

            trackers[[c]] <- tr

            genome_summary[[length(genome_summary)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=c,
                    excluded_sample=colnames(y)[j],
                    excluded_group=
                        score_rows$clinical_group[j],
                    tested_genes=length(beta),
                    FDR05=sum(q<0.05),
                    primary_retained=sum(b$retained),
                    primary_retention_preserved=sum(
                        b$retained & stable_significant
                    ),
                    original_retained=sum(
                        original_retained
                    ),
                    logFC_correlation=cor(
                        beta,p$logFC
                    )
                )

            records[[length(records)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=c,
                    excluded_sample=colnames(y)[j],
                    excluded_canonical_sample=
                        score_rows$canonical_sample_id[j],
                    excluded_group=
                        score_rows$clinical_group[j],
                    frozen_gene_symbol=
                        arch$frozen_gene_symbol,
                    architecture_class=
                        arch$architecture_class,
                    logFC_original=o$logFC[idx],
                    FDR_original=o$adj.P.Val[idx],
                    logFC_primary=p$logFC[idx],
                    FDR_primary=p$adj.P.Val[idx],
                    logFC_LOSO=beta[idx],
                    P_LOSO=pv[idx],
                    FDR_LOSO=q[idx],
                    primary_retained=b$retained[idx],
                    direction_preserved=
                        same_direction[idx],
                    significance_preserved=
                        stable_significant[idx],
                    original_retained_LOSO=
                        original_retained[idx]
                )
        }

        if (j%%20==0 || j==ncol(y)) {
            cat(
                platform,
                "completed",j,
                "/",ncol(y),"refits\n"
            )
        }
    }

    # Save genome-wide stability without retaining
    # every genome-wide refit table in memory.

    for (i in seq_len(nrow(ss))) {

        c <- ss$contrast[i]
        b <- baseline[[c]]
        tr <- trackers[[c]]

        genome_stability[[length(genome_stability)+1]] <-
            data.frame(
                platform=platform,
                contrast=c,
                annotation,
                original_logFC=b$original$logFC,
                original_FDR=b$original$adj.P.Val,
                primary_logFC=b$primary$logFC,
                primary_FDR=b$primary$adj.P.Val,
                primary_retained=b$retained,
                refits=ncol(y),
                direction_count=tr$direction_count,
                significance_count=
                    tr$significance_count,
                all_refits_direction_preserved=
                    tr$direction_count==ncol(y),
                all_refits_significance_preserved=
                    tr$significance_count==ncol(y),
                minimum_logFC=tr$minimum_logFC,
                maximum_logFC=tr$maximum_logFC,
                maximum_FDR=tr$maximum_FDR,
                maximum_absolute_logFC_change=
                    tr$maximum_abs_change
            )
    }
}

records <- do.call(rbind,records)
genome_summary <- do.call(rbind,genome_summary)
model_audit <- do.call(rbind,model_audit)
genome_stability <- do.call(rbind,genome_stability)
replay_audit <- do.call(rbind,replay_audit)

stopifnot(
    nrow(records)==110670,
    nrow(genome_summary)==651,
    nrow(model_audit)==241,
    nrow(genome_stability)==107746,
    nrow(replay_audit)==24,
    all(replay_audit$discrepancies==0),
    all(model_audit$full_rank)
)

write_tsv(records,"FROZEN170_LOSO_RECORDS.tsv")

write_tsv(
    genome_summary,
    "GENOME_WIDE_LOSO_REFIT_SUMMARY.tsv"
)

write_tsv(
    genome_stability,
    "GENOME_WIDE_LOSO_STABILITY.tsv"
)

write_tsv(model_audit,"LOSO_MODEL_AUDIT.tsv")

write_tsv(
    replay_audit,
    "PRIMARY_REPLAY_AUDIT.tsv"
)

capture.output(
    sessionInfo(),
    file=file.path(out,"R_SESSION_INFO.txt")
)

cat("\nSAMPLE_INFLUENCE_MODELS=PASS\n")
