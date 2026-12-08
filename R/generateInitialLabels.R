#' @title Generate initial labels
#' @description For V views, generate initial labels allowing for both
#' semi-supervised and unsupervised views.
#' @param labels $N x V$ matrix of initial labels. The actual values passed only
#' matter for semi-supervised views (i.e. the views for which some labels are
#' observed). Unless ``labels_as_intended = TRUE``, only the labels of the fixed
#' items are used: the others are drawn here, and may be ``NA``.
#' @param fixed $N x V$ matrix indicating which labels are observed and hence
#' fixed. If the vth column has no 1's then this view is unsupervised.
#' @param alpha The concentration parameter (vector).
#' @param K The number of components modelled in each  view.
#' @param labels_as_intended Logical indicating if ``labels`` is the intended
#' output.
#' @return An N vector of labels.
#' @export
generateInitialLabels <- function(labels, fixed, K, alpha,
                                  labels_as_intended = FALSE) {
  V <- ncol(fixed)
  N <- nrow(fixed)

  view_indices <- seq(1, V)

  is_semisupervised <- apply(fixed, 2, function(x) any(x == 1))

  not_a_matrix <- !is.matrix(labels)

  if (not_a_matrix) {
    stop("``initial_labels`` must be a matrix of integers.")
  }

  wrong_number_of_views <- ncol(labels) != V
  if (wrong_number_of_views) {
    stop("Number of columns in labels must equal number of datasets/views in ``X``")
  }

  wrong_number_of_samples <- nrow(labels) != N
  if (wrong_number_of_samples) {
    stop("Number of rows in labels must equal number in each dataset/view in ``X``")
  }

  for (v in view_indices) {
    labels_v <- labels[, v]
    fixed_v <- fixed[, v]
    K_v <- K[v]
    alpha_v <- alpha[v]

    if (labels_as_intended) {
      if (anyNA(labels_v)) {
        stop("View ", v, ": `initial_labels` contains NA. NA is allowed only for the unfixed items of a ",
             "semi-supervised view, and only with `initial_labels_as_intended = FALSE`.", call. = FALSE)
      }
      checkLabels(labels_v, K_v)
    } else {
      if (is_semisupervised[v]) {
        if (anyNA(labels_v[fixed_v == 1])) {
          stop("View ", v, ": `initial_labels` is NA for a fixed item. The labels of fixed items are the ",
               "observed classes and must be given; NA is allowed only for unfixed items.", call. = FALSE)
        }

        # The labels of unobserved items are ignored (they may be NA); assign
        # them to an arbitrary class, in this case 1, until they are drawn below.
        labels_v[which(fixed_v == 0)] <- 1

        # Only need to check semisueprvised labels closely as all of the
        # unsupervised labels are generated
        checkLabels(labels_v, K_v)
        labels_v <- generateInitialSemiSupervisedLabels(labels_v, fixed_v)

        # # Check the labels are all contiguous, i.e. all values in the range 0 to K-1
        # # are represented
        # non_contiguous_labels <- max(labels_v) != (length(unique(labels_v)))
        # 
        # if (non_contiguous_labels) {
        #   stop("initial labels are not all contiguous integers.")
        # }
      } else {
        labels_v <- generateInitialUnsupervisedLabels(N, alpha_v, K_v)
      }
    }

    # In a semi-supervised view the C++ sampler keeps every component that holds an
    # observed label in place, whatever its index; contiguous 0-based codes with the
    # observed classes first (in sorted order) are used so that class k of the
    # sorted observed classes is component k - 1 of the output.
    if (is_semisupervised[v]) {
      labels_v <- .recodeSemiSupervised(labels_v, fixed_v)
    }

    # Check that the initial labels starts at 0, if not remedy this.
    no_zero_label <- !any(labels_v == 0)

    if (no_zero_label) {
      labels_v <- as.numeric(as.factor(labels_v)) - 1
    }

    # Update the labels matrix with the vector for the current view
    labels[, v] <- labels_v
  }
  labels
}

# Internal: contiguous 0-based labels for a semi-supervised view. The classes of the
# observed items come first, in sorted order; any other value present (unobserved
# items given arbitrary starting labels) follows, in sorted order.
.recodeSemiSupervised <- function(labels, fixed) {
  observed_classes <- sort(unique(labels[fixed == 1]))
  other <- sort(setdiff(unique(labels), observed_classes))
  match(labels, c(observed_classes, other)) - 1
}

# Internal: the number of distinct observed classes C of each view (0 for an
# unsupervised view). In a semi-supervised view components 1, ..., C hold the
# observed classes and are anchored; components C + 1, ..., K are exchangeable.
.mdirNObservedClasses <- function(labels, fixed) {
  vapply(seq_len(ncol(fixed)), function(v) {
    length(unique(labels[fixed[, v] == 1, v]))
  }, integer(1))
}

# Internal: for each view, the class code (in the user's `labels`) of each
# component, matching the recoding of .recodeSemiSupervised(). Component k of a
# semi-supervised view (k - 1 in the 0-based `allocations`) is the k-th smallest
# observed class. Components beyond the C observed classes hold no observed
# class and are given the codes m + 1, ..., m + K - C, where m is the largest
# code observed in any view: views often share one coding (prepareMDILabels()),
# so a class observed only in another view must not be reused. NULL for
# unsupervised views.
.mdirClassMap <- function(labels, fixed, K) {
  V <- ncol(fixed)
  class_map <- vector("list", V)
  observed_any <- fixed == 1
  if (!any(observed_any)) {
    return(class_map)
  }
  top <- max(labels[observed_any])
  for (v in seq_len(V)) {
    observed <- fixed[, v] == 1
    if (any(observed)) {
      observed_classes <- sort(unique(labels[observed, v]))
      n_extra <- max(K[v] - length(observed_classes), 0)
      class_map[[v]] <- as.integer(c(observed_classes, top + seq_len(n_extra)))
    }
  }
  class_map
}
