suppressPackageStartupMessages(library(limma))

out <- "runtime_test_logs/B2-C-III"

read_tsv <- function(name) {
    read.delim(
        file.path(out,name),
        check.names=FALSE,
        stringsAsFactors=FALSE
    )
}

write_tsv <- function(x,name) {
    write.table(
        x,file.path(out,name),
        sep="\t",quote=FALSE,
        row.names=FALSE,na="NA"
    )
}

audit <- list()
registry <- list()
participant_audit <- list()

fit_model <- function(y,design,dataset,study,model) {

    stopifnot(
        all(is.finite(y)),
        ncol(y)==nrow(design),
        qr(design)$rank==ncol(design),
        nrow(design)>ncol(design)
    )

    eligible <- apply(y,1,var)>0

    yy <- y[eligible,,drop=FALSE]

    stopifnot(nrow(yy)>0)

    fit <- eBayes(
        lmFit(yy,design),
        trend=FALSE,
        robust=FALSE
    )

    z <- topTable(
        fit,
        coef="infected",
        number=Inf,
        adjust.method="BH",
        sort.by="none"
    )

    z$feature_id <- rownames(z)

    names(z)[names(z)=="logFC"] <- "effect"

    z <- z[,c(
        "feature_id","effect","AveExpr",
        "t","P.Value","adj.P.Val","B"
    )]

    stopifnot(
        nrow(z)==sum(eligible),
        all(is.finite(z$effect)),
        all(is.finite(z$adj.P.Val))
    )

    filename <- paste0(
        dataset,"_",
        gsub("[^A-Za-z0-9]+","_",study),
        "_",model,".tsv"
    )

    write_tsv(z,filename)

    audit[[length(audit)+1]] <<- data.frame(
        dataset=dataset,
        study=study,
        model=model,
        participants=ncol(y),
        infected=sum(design[,"infected"]==1),
        uninfected=sum(design[,"infected"]==0),
        features_input=nrow(y),
        features_tested=nrow(z),
        rank=qr(design)$rank,
        coefficients=ncol(design),
        significant=sum(z$adj.P.Val<0.05),
        status="PASS"
    )

    registry[[length(registry)+1]] <<- data.frame(
        dataset=dataset,
        study=study,
        model=model,
        file=filename
    )

    cat(
        dataset,study,model,
        "N=",ncol(y),
        "tested=",nrow(z),
        "FDR05=",sum(z$adj.P.Val<0.05),"\n"
    )
}

cat("=== GSE73072 LONGITUDINAL MODELS ===\n")

x <- read_tsv("GSE73072_EXPRESSION.tsv.gz")
m <- read_tsv("GSE73072_METADATA.tsv")

y <- as.matrix(x[,-1])
rownames(y) <- x$feature_id

stopifnot(
    identical(colnames(y),m$sample_id),
    all(is.finite(y)),
    length(unique(m$join_key))==141,
    length(unique(m$study))==7
)

for(study in sort(unique(m$study))) {

    sm <- m[m$study==study,]
    ids <- unique(sm$join_key)

    primary <- list()
    sensitivity <- list()

    primary_group <- integer()
    sensitivity_group <- integer()

    for(id in ids) {

        s <- sm[sm$join_key==id,]

        baseline <- s[s$hour<=0,]
        followup <- s[s$hour>0,]

        stopifnot(
            nrow(baseline)>=1,
            nrow(followup)>=1,
            length(unique(s$infected))==1
        )

        b <- rowMeans(
            y[,baseline$sample_id,drop=FALSE]
        )

        response <- sweep(
            y[,followup$sample_id,drop=FALSE],
            1,b,"-"
        )

        primary[[id]] <- rowMeans(response)
        primary_group[id] <- s$infected[1]

        f <- followup[followup$hour<=120,]
        times <- sort(unique(f$hour))

        sensitivity_eligible <- length(times)>=2

        if(sensitivity_eligible) {

            yy <- vapply(
                times,
                function(h) {
                    rowMeans(
                        y[,f$sample_id[f$hour==h],
                          drop=FALSE]
                    )-b
                },
                numeric(nrow(y))
            )

            delta <- diff(times)

            auc <- rowSums(
                sweep(
                    (
                        yy[,-ncol(yy),drop=FALSE]+
                        yy[,-1,drop=FALSE]
                    )/2,
                    2,delta,"*"
                )
            )

            sensitivity[[id]] <- auc/sum(delta)
            sensitivity_group[id] <- s$infected[1]
        }

        participant_audit[[
            length(participant_audit)+1
        ]] <- data.frame(
            study=study,
            join_key=id,
            infected=s$infected[1],
            baseline_samples=nrow(baseline),
            followup_samples=nrow(followup),
            sensitivity_timepoints=length(times),
            sensitivity_eligible=sensitivity_eligible,
            sensitivity_first_hour=if(length(times)>0)
                min(times) else NA,
            sensitivity_last_hour=if(length(times)>0)
                max(times) else NA
        )
    }

    yy <- do.call(cbind,primary)

    infected <- as.numeric(
        primary_group[colnames(yy)]
    )

    stopifnot(
        length(unique(infected))==2,
        all(table(infected)>=3)
    )

    fit_model(
        yy,model.matrix(~infected),
        "GSE73072",study,
        "PRIMARY_MEAN_RESPONSE"
    )

    yy <- do.call(cbind,sensitivity)

    infected <- as.numeric(
        sensitivity_group[colnames(yy)]
    )

    stopifnot(
        length(unique(infected))==2,
        all(table(infected)>=3)
    )

    fit_model(
        yy,model.matrix(~infected),
        "GSE73072",study,
        "TIME_WEIGHTED_120H"
    )
}

write_tsv(
    do.call(rbind,participant_audit),
    "PARTICIPANT_RESPONSE_AUDIT.tsv"
)

rm(x,y,m)

cat("\n=== GSE157240 EXPLORATORY MODELS ===\n")

x <- read_tsv("GSE157240_EXPRESSION.tsv.gz")
m <- read_tsv("GSE157240_METADATA.tsv")

y <- as.matrix(x[,-1])
rownames(y) <- x$feature_id

stopifnot(
    identical(colnames(y),m$expression_sample),
    ncol(y)==85,
    all(is.finite(y))
)

infected <- as.numeric(m$infected)
sex <- factor(m$Sex)

stopifnot(sum(infected)==65)

fit_model(
    y,model.matrix(~infected),
    "GSE157240","Influenza",
    "EXPLORATORY_UNADJUSTED"
)

fit_model(
    y,model.matrix(~infected+sex),
    "GSE157240","Influenza",
    "EXPLORATORY_SEX_ADJUSTED"
)

stopifnot(length(registry)==16)

write_tsv(
    do.call(rbind,audit),
    "VALIDATION_MODEL_AUDIT.tsv"
)

write_tsv(
    do.call(rbind,registry),
    "VALIDATION_CONTRAST_REGISTRY.tsv"
)

capture.output(
    sessionInfo(),
    file=file.path(out,"R_SESSION_INFO.txt")
)

cat("\nVALIDATION_MODELS=PASS\n")
