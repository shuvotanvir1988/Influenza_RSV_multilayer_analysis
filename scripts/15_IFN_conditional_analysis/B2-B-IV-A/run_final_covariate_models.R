#!/usr/bin/env Rscript

source(
    "runtime_test_logs/B2-B-IV-A/verified_limma_functions.R"
)

base <- file.path(
    root,"results/DS001_GSE38900/cell_composition"
)

pcs <- read_tsv(file.path(
    base,"sensitivity",
    "DS001_GSE38900_MCPcounter_composition_PCs.tsv"
))

loadings <- read_tsv(file.path(
    base,"sensitivity",
    "DS001_GSE38900_MCPcounter_composition_PC_loadings.tsv"
))

inventory <- read_tsv(file.path(
    base,"tables",
    "DS001_GSE38900_cell_composition_sample_inventory.tsv"
))

stopifnot(
    nrow(pcs)==241,
    nrow(inventory)==241,
    !anyDuplicated(paste(pcs$platform,pcs$sample)),
    !anyDuplicated(inventory$canonical_sample_id)
)

audits <- list()
results <- list()
pca_audits <- list()

for (platform in c("GPL10558","GPL6884")) {

    cat("\n=== PLATFORM:",platform,"===\n")

    ep <- inputs$path[
        inputs$platform==platform &
        inputs$source_role=="expression"
    ]

    stopifnot(length(ep)==1)

    x <- read_tsv(file.path(root,ep))
    annotation <- x[,annotation_cols]

    y <- as.matrix(
        x[,!colnames(x)%in%annotation_cols]
    )

    mode(y) <- "numeric"
    rownames(y) <- annotation$gene_symbol

    stopifnot(
        all(is.finite(y)),
        !anyDuplicated(key(annotation)),
        !anyDuplicated(rownames(y))
    )

    ar <- augmented[
        augmented$platform==platform &
        augmented$model=="IFN220",
    ]

    stopifnot(nrow(ar)==1)

    a <- read_tsv(file.path(root,ar$path))

    stopifnot(
        identical(
            a$expression_sample_id,colnames(y)
        )
    )

    design <- as.matrix(
        a[,!names(a)%in%c(
            "design_row","expression_sample_id"
        )]
    )

    stopifnot(
        "IFN220"%in%colnames(design),
        qr(design)$rank==ncol(design)
    )

    # Align composition scores and PCs.

    p <- pcs[pcs$platform==platform,]

    stopifnot(
        nrow(p)==ncol(y),
        setequal(p$sample,colnames(y))
    )

    p <- p[match(colnames(y),p$sample),]

    stopifnot(
        identical(p$sample,colnames(y))
    )

    raw <- read_tsv(file.path(
        base,"estimates",
        paste0(
            "DS001_GSE38900_",platform,
            "_MCPcounter_scores.tsv"
        )
    ))

    l <- loadings[
        loadings$platform==platform,
    ]

    stopifnot(
        !anyDuplicated(raw$cell_type),
        !anyDuplicated(l$cell_type),
        all(l$cell_type%in%raw$cell_type),
        all(colnames(y)%in%names(raw))
    )

    raw <- raw[
        match(l$cell_type,raw$cell_type),
        colnames(y),drop=FALSE
    ]

    z <- scale(t(as.matrix(raw)))

    pc_names <- c("PC1","PC2","PC3")

    reconstructed <- z %*%
        as.matrix(l[,pc_names])

    observed <- as.matrix(p[,pc_names])

    correlations <- diag(
        cor(reconstructed,observed)
    )

    stopifnot(
        all(is.finite(correlations)),
        all(abs(correlations)>0.999999)
    )

    pca_audits[[platform]] <- data.frame(
        platform=platform,
        PC=pc_names,
        reconstruction_correlation=correlations,
        samples=nrow(p)
    )

    # Align sex through verified canonical IDs.

    sr <- scores[scores$platform==platform,]

    sr <- sr[
        match(colnames(y),sr$expression_sample_id),
    ]

    stopifnot(
        identical(
            sr$expression_sample_id,colnames(y)
        )
    )

    m <- inventory[
        match(
            sr$canonical_sample_id,
            inventory$canonical_sample_id
        ),
    ]

    stopifnot(
        identical(
            m$canonical_sample_id,
            sr$canonical_sample_id
        ),
        all(m$platform_id==platform),
        all(m$sex_standardized%in%c("Female","Male"))
    )

    sex_Male <- as.integer(
        m$sex_standardized=="Male"
    )

    if (platform=="GPL6884") {
        stopifnot(
            all(design[,"sex_Male"]==sex_Male)
        )
    }

    pc3 <- as.matrix(p[,pc_names])

    designs <- list(
        IFN220_PC3=cbind(design,pc3)
    )

    if (platform=="GPL10558") {

        designs$IFN220_SEX <- cbind(
            design,sex_Male=sex_Male
        )

        designs$IFN220_PC3_SEX <- cbind(
            design,pc3,sex_Male=sex_Male
        )
    }

    ss <- specs[specs$platform==platform,]

    for (model in names(designs)) {

        d <- designs[[model]]
        rank <- qr(d)$rank
        rdf <- nrow(d)-rank

        stopifnot(
            all(is.finite(d)),
            rank==ncol(d),
            rdf>=20
        )

        ifn <- d[,"IFN220"]

        ifn_fit <- lm.fit(
            d[,colnames(d)!="IFN220",drop=FALSE],
            ifn
        )

        vif <- sum((ifn-mean(ifn))^2) /
            sum(ifn_fit$residuals^2)

        stopifnot(is.finite(vif))

        audits[[length(audits)+1]] <- data.frame(
            platform=platform,
            model=model,
            samples=nrow(d),
            coefficients=ncol(d),
            rank=rank,
            residual_df=rdf,
            IFN220_VIF=vif
        )

        fit <- fit_model(y,d,platform)

        for (i in seq_len(nrow(ss))) {

            s <- ss[i,]

            tt <- extract_results(
                fit,s$coefficient,annotation
            )

            stopifnot(
                nrow(tt)==nrow(y),
                !anyDuplicated(key(tt)),
                max(abs(
                    p.adjust(tt$P.Value,"BH") -
                    tt$adj.P.Val
                ))<1e-10
            )

            name <- paste0(
                s$contrast,"_",model,".tsv"
            )

            write_tsv(tt,name)

            results[[length(results)+1]] <-
                data.frame(
                    platform=platform,
                    contrast=s$contrast,
                    model=model,
                    tested_genes=nrow(tt),
                    FDR05=sum(tt$adj.P.Val<0.05),
                    file=name
                )

            cat(
                model,s$contrast,
                "FDR05:",sum(tt$adj.P.Val<0.05),
                "\n"
            )
        }
    }
}

audit <- do.call(rbind,audits)
registry <- do.call(rbind,results)

stopifnot(
    nrow(audit)==4,
    nrow(registry)==6
)

write_tsv(audit,"FINAL_MODEL_AUDIT.tsv")
write_tsv(registry,"FINAL_CONTRAST_REGISTRY.tsv")

write_tsv(
    do.call(rbind,pca_audits),
    "PCA_RECONSTRUCTION_AUDIT.tsv"
)

capture.output(
    sessionInfo(),
    file=file.path(out,"R_SESSION_INFO.txt")
)

cat("\nFINAL_COVARIATE_MODELS=PASS\n")
