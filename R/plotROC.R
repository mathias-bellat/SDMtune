#' Plot ROC curve
#'
#' Plot the ROC curve of the given model and print the AUC value.
#'
#' @param model \linkS4class{SDMmodel} or \linkS4class{SDMmodelCV} object.
#' @param test \linkS4class{SWD} object. The testing dataset.
#' @param show_cv Option to show or not the cross-validation curve, only for \linkS4class{SDMmodelCV} object.
#' @param show_folds Option to show the different folds for \linkS4class{SDMmodelCV} object.
#'
#' @return A \link[ggplot2]{ggplot} object.
#' @export
#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot aes
#'
#' @author Sergio Vignali
#'
#' @examples
#' # Acquire environmental variables
#' files <- list.files(path = file.path(system.file(package = "dismo"), "ex"),
#'                     pattern = "grd",
#'                     full.names = TRUE)
#'
#' predictors <- terra::rast(files)
#'
#' # Prepare presence and background locations
#' p_coords <- virtualSp$presence
#' bg_coords <- virtualSp$background
#'
#' # Create SWD object
#' data <- prepareSWD(species = "Virtual species",
#'                    p = p_coords,
#'                    a = bg_coords,
#'                    env = predictors,
#'                    categorical = "biome")
#'
#' # Split presence locations in training (80%) and testing (20%) datasets
#' datasets <- trainValTest(data,
#'                          test = 0.2,
#'                          only_presence = TRUE)
#' train <- datasets[[1]]
#' test <- datasets[[2]]
#'
#' # Train a model
#' model <- train(method = "Maxnet",
#'                data = train,
#'                fc = "l")
#'
#' # Plot the training ROC curve
#' plotROC(model)
#'
#' # Plot the training and testing  ROC curves
#' plotROC(model,
#'         test = test)
#'
#' # For CV model
#' model <- train(method = "Maxnet",
#'                data = train,
#'                fc = "l")
#' folds <- randomFolds(train,
#' k = 4,
#' only_presence = TRUE,
#' seed = 25)
#'
#' # Train the model
#' cv_model <- train("Maxent",
#'                  data = train,
#'                  folds = folds)
#'
#' # Plot the training ROC curve
#' plotROC(cv_model)
#'
#' # Plot the training and testing  ROC curves
#' plotROC(cv_model,
#'         test = test)
#'
#' # Plot the training and CV curves
#' plotROC(cv_model,
#'         show_cv = TRUE)
#'
#' # Plot the training and each folds curves
#' plotROC(cv_model,
#'         show_folds = TRUE)

plotROC <- function(model,
                         test = NULL,
                         show_cv = FALSE,
                         show_folds = FALSE) {

  if (!requireNamespace("plotROC", quietly = TRUE)) {
    cli::cli_abort(
      "Please install package {.pkg plotROC} to use this function",
      call = NULL
    )
  }

  if (inherits(model, "SDMmodel")) {

    if (show_folds)
      cli::cli_warn("{.var show_folds} is ignored for a single model")
    show_cv    <- FALSE
    show_folds <- FALSE


    if (inherits(model@model, "Maxent")) {
      type <- "raw"
    } else {
      type <- "link"
    }

    df <- data.frame(set = "Train", pa = model@data@pa,
                     pred = predict(model, data = model@data, type = type),
                     stringsAsFactors = FALSE)
    auc <- auc(model)
    labels <- paste("Train", round(auc, 3))

    if (!is.null(test)) {
      df_test <- data.frame(set = "Test", pa = test@pa,
                            pred = predict(model, data = test, type = type),
                            stringsAsFactors = FALSE)
      df <- rbind(df, df_test)
      auc <- auc(model, test = test)
      labels <- c(paste("Test", round(auc, 3)), labels)
    }

    my_plot <- ggplot(df, aes(m = .data$pred, d = .data$pa, group = .data$set)) +
      plotROC::geom_roc(n.cuts = 0, aes(color = .data$set), size = 0.5) +
      ggplot2::scale_color_discrete(name = "AUC", labels = labels) +
      ggplot2::geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), color = "grey",
                            linetype = 2) +
      ggplot2::labs(x = "False Positive Rate", y = "True Positive Rate") +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal() +
      ggplot2::theme(text = ggplot2::element_text(colour = "#666666"))

    if (!is.null(test)) {
      my_plot <- my_plot +
        ggplot2::guides(colour = ggplot2::guide_legend(reverse = TRUE))
    }

    my_plot

  }

  else if (inherits(model, "SDMmodelCV")) {

    models <- model@models
    k    <- length(models)

    if (inherits(models[[1]]@model, "Maxent")) {
      type <- "raw"
    } else {
      type <- "link"
    }

    grid <- seq(0, 1, length.out = 1001)

    roc_curve <- function(pred, pa) {
      o <- order(pred, decreasing = TRUE)
      pred <- pred[o]
      pa <- pa[o]
      keep <- c(diff(pred) != 0, TRUE)          # one point per distinct threshold
      data.frame(fpr = c(0, cumsum(pa == 0)[keep] / sum(pa == 0)),
                 tpr = c(0, cumsum(pa == 1)[keep] / sum(pa == 1)))
    }

    fold_auc <- function(pred, pa) {            # Mann-Whitney
      n1 <- as.numeric(sum(pa == 1))
      n0 <- as.numeric(sum(pa == 0))
      (sum(rank(pred)[pa == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    }


    summarise_folds <- function(name, preds, pas) {
      ok <- which(vapply(pas, function(p) any(p == 1) && any(p == 0), logical(1)))
      if (length(ok) < 2)
        cli::cli_abort("{name}: at least 2 folds with both classes are required",
                       call = NULL)
      if (length(ok) < length(pas))
        cli::cli_warn("{name}: {length(pas) - length(ok)} fold(s) ignored (a single class)")

      aucs <- as.numeric(mapply(fold_auc, preds[ok], pas[ok]))
      rocs <- Map(roc_curve, preds[ok], pas[ok])
      tprs <- vapply(rocs, function(r)
        stats::approx(r$fpr, r$tpr, xout = grid, ties = "ordered")$y,
        numeric(length(grid)))
      m <- rowMeans(tprs)
      s <- apply(tprs, 1, stats::sd)
      label <- sprintf("%s %.3f \u00b1 %.3f", name, mean(aucs), stats::sd(aucs))

      list(
        label = label,
        mean  = data.frame(set = label, fpr = c(0, grid), tpr = c(0, m),
                           lo = c(0, pmax(m - s, 0)), hi = c(0, pmin(m + s, 1))),
        folds = do.call(rbind, Map(function(r, i, a)
          cbind(set = sprintf("Fold %d %.3f", i, a), r), rocs, ok, aucs)),
        stats = data.frame(set = name, folds = length(ok), mean = mean(aucs),
                           sd = stats::sd(aucs), min = min(aucs), max = max(aucs))
      )
    }

    # CV: each model is evaluated on its held-out fold
    cv_set <- NULL
    if (show_cv || show_folds) {
      held_out <- lapply(seq_along(models), function(i) which(model@folds$test[, i]))
      cv_set <- summarise_folds(
        "CV",
        Map(function(m, i) predict(m, data = model@data, type = type)[i],
            models, held_out),
        lapply(held_out, function(i) model@data@pa[i]))
    }

    # Train: each model is evaluated on its own training data
    train_set <- summarise_folds(
      "Train",
      lapply(models, function(m) predict(m, data = m@data, type = type)),
      lapply(models, function(m) m@data@pa))

    # Test: each model is evaluated on the independent dataset
    test_set <- NULL
    if (!is.null(test))
      test_set <- summarise_folds(
        "Test",
        lapply(models, function(m) predict(m, data = test, type = type)),
        rep(list(test@pa), length(models)))

    # ---- 5. Plot ----
    # Mean curve of one dataset (with a ± 1 sd band when the folds are hidden)
    add_mean <- function(p, set) {
      if (!show_folds)
        p <- p + ggplot2::geom_ribbon(
          data = set$mean,
          ggplot2::aes(x = .data$fpr, ymin = .data$lo, ymax = .data$hi,
                       fill = .data$set),
          alpha = 0.15, show.legend = FALSE)
      p + ggplot2::geom_path(
        data = set$mean,
        ggplot2::aes(x = .data$fpr, y = .data$tpr, colour = .data$set),
        linewidth = 1.1)
    }

    # Base plot with the diagonal
    p <- ggplot2::ggplot() +
      ggplot2::annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
                        colour = "grey", linetype = 2)
    cols   <- c()      # colour of each curve, named by its legend label
    widths <- c()      # line width of each curve in the legend

    # Add the folds (each model on its held-out fold), below the mean curves
    if (show_folds) {
      p <- p + ggplot2::geom_path(
        data = cv_set$folds,
        ggplot2::aes(x = .data$fpr, y = .data$tpr, colour = .data$set),
        linewidth = 0.6)
      fold_labels <- unique(cv_set$folds$set)
      n_folds <- length(fold_labels)
      # the palest colours at the end of the palette are dropped
      cols   <- stats::setNames(
        grDevices::hcl.colors(ceiling(n_folds * 1.25), "Plasma")[seq_len(n_folds)],
        fold_labels)
      widths <- rep(0.6, n_folds)
    }

    # Add the Train data
    p <- add_mean(p, train_set)
    cols   <- c(stats::setNames("#0072B2", train_set$label), cols)
    widths <- c(1.1, widths)

    # Add the Test data
    if (!is.null(test_set)) {
      p <- add_mean(p, test_set)
      cols   <- c(stats::setNames("#009E73", test_set$label), cols)
      widths <- c(1.1, widths)
    }

    # Add the CV data (mean of the held-out folds)
    if (show_cv) {
      p <- add_mean(p, cv_set)
      cols   <- c(stats::setNames("black", cv_set$label), cols)
      widths <- c(1.1, widths)
    }

    # Legend, axes and theme
    my_plot <- p +
      ggplot2::scale_colour_manual(name = "AUC (mean \u00b1 sd)", values = cols,
                                   breaks = names(cols)) +
      ggplot2::guides(colour = ggplot2::guide_legend(
        override.aes = list(linewidth = widths))) +
      ggplot2::scale_fill_manual(values = cols, guide = "none") +
      ggplot2::labs(x = "False Positive Rate", y = "True Positive Rate") +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal() +
      ggplot2::theme(text = ggplot2::element_text(colour = "#666666"))


  } else {
    cli::cli_abort("Please use a {.cls SDMmodel} or {.cls SDMmodelCV} object",
                   call = NULL)
  }
  my_plot
}
