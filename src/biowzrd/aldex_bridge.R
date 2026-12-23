args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("ALDEx3", quietly = TRUE)) stop("Install ALDEx3 in the R environment used by Rscript.")
desc <- utils::packageDescription("ALDEx3")
info <- c(R = R.version.string, ALDEx3 = desc$Version,
          revision = if (is.null(desc$RemoteSha)) "unknown" else desc$RemoteSha)
if (identical(args, "version")) {
  cat(paste(info, collapse = "\t"))
  quit(status = 0)
}
Y <- as.matrix(read.delim("matrix.tsv", row.names = 1, check.names = FALSE))
design <- read.delim("design.tsv", row.names = 1)
stopifnot(identical(colnames(Y), rownames(design)))
model <- ~ condition
if (args[4] == "paired") {
  design$subject <- factor(design$subject)
  model <- ~ subject + condition
}
X <- model.matrix(model, design)
if (qr(X)$rank != ncol(X) || nrow(X) <= ncol(X)) stop("Unidentifiable design")
set.seed(as.integer(args[1]))
fit <- ALDEx3::aldex(Y = Y, X = model, data = design, method = "lm", n.cores = 1,
                    nsample = as.integer(args[2]), scale = ALDEx3::clr.sm,
                    gamma = as.numeric(args[3]), streamsize = 256, test = "t.HC3",
                    p.adjust.method = "BH", onesided = FALSE,
                    return.pars = c("X", "estimate", "std.error", "p.val", "p.val.adj"))
i <- match("condition", rownames(fit$X))
stopifnot(!is.na(i), identical(colnames(fit$p.val), rownames(Y)),
          identical(colnames(fit$p.val.adj), rownames(Y)), nrow(Y) == dim(fit$estimate)[2],
          dim(fit$estimate)[3] == as.integer(args[2]))
res <- data.frame(id = rownames(Y), mean_log2_effect = rowMeans(fit$estimate[i, , ]),
                  mean_hc3_se = rowMeans(fit$std.error[i, , ]),
                  p = fit$p.val[i, ], p_adj_bh = fit$p.val.adj[i, ])
if (!any(is.finite(res$p))) stop("No estimable ALDEx3 tests")
write.table(res, "result.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
packages <- sort(loadedNamespaces())
info <- c(info, packages = paste(paste(packages, vapply(packages, function(x) {
  as.character(utils::packageVersion(x))
}, character(1)), sep = "="), collapse = ","))
writeLines(paste(names(info), info, sep = "\t"), "runtime.tsv")
