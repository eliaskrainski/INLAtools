#' Build a `cgeneric` object for mixing latent model(s).
#' @description
#' Build `cgeneric` to implement a multivariate model, see details.
#' @param model a `cgeneric` model or a list of `m` `cgeneric` models,
#' depending on `q` parameters.
#' @param m number of latent process model(s) to be mixed.
#' @param p dimension of the resulting (output) process.
#' @param lambda length `p` (or one if all equal) numeric vector
#' to specify the prior for the mixing weights for each output process.
#' See details.
#' @param sigma.prior.reference numeric vector to set the reference
#' for each overall standard deviation parameter for its PC-prior.
#' Use this only if the variance for each latent model is fixed.
#' @param sigma.prior.probability numeric vector to
#' set the probability `a` on the probability statement of the PC
#' prior for each (output) marginal variance parameter.
#' The probability statement is
#' P(sigma < `sigma.prior.reference`) = a. If missing, all the
#' marginal variances are considered fixed to `sigma.prior.reference`.
#' If a vector is given and a probability is NA, 0 or 1, the
#' corresponding `sigma.prior.reference` will be used as fixed.
#' @param id.param integer to assign with param of the
#' latent model is to be ordered. From 1 to `q`.
#' If not specified it will take the first.
#' This may be ignored if `model` is a list, e. g., if each model
#' has already a different signature.
#' @param fixed.model.param to specify fixed parameter values for `model`.
#' If `model` has two parameters, `c(0, NA)` set the first fixed at 0
#' when evaluating `model`. It can be supplied as a `m` times `q` matrix
#' whose lines are to build each of the `m` latent precision matrices.
#' @param ... possible additional arguments.
#' @details
#' Let `U` be a n-times-m matrix whose columns are
#' realizations of `m` Gaussian processes.
#' The output process is \eqn{X=\Lambda U}, where
#' \eqn{\Lambda} is a matrix of mixing parameters.
#' Several kinds of multivariate models can be build.
#' One is to build the model proposed by
#' Martinez-Beneito, M.A., (2013).
#' TO DO: more, such as the non-square case.
#' @references
#' Martinez-Beneito, M.A., (2013).
#' A general modelling framework for multivariate disease mapping.
#' Biometrika 100, 539–553. <doi:10.1093/biomet/ast023>.
#' @return a `cgeneric` object, see [cgeneric-class()].
#' @export
cgeneric_Mmodel <-
  function(model,
           m,p,
           lambda,
           sigma.prior.reference,
           sigma.prior.probability,
           id.param,
           fixed.model.param,
           ...) {

    dotArgs <- list(...)
    if(is.null(dotArgs$debug)) {
      dotArgs$debug <- FALSE
    }
    stopifnot(m>0)
    stopifnot(p>0)
    mdim <- as.integer(m)[1]
    pdim <- as.integer(p)[1]

    if(inherits(model, "list")) {
      if(length(model)>1) {
        warning("Work in progress ... first model taken")
      }
      model <- model[[1]]
    }

    if((m==1) & inherits(model, "list")) {
      if(length(model)>1)
        warning('"m=1": Only first cgeneric model is taken!')
      model <- model[[1]]
    }

    if(inherits(model, "list")) {
      stopfinot(length(model)==m)
      stopifnot(all(sapply(model, inherits, what = "cgeneric")|
                      sapply(model, inherits, what = "inla.cgeneric")))
      stopifnot(all.equal(model[[1]]$f$n,
                          sapply(model[-1], function(m) m$f$n)))
      nM1 <- model[[1]]$f$n
    } else {
      stopifnot(inherits(model, "cgeneric") |
                  inherits(model, "inla.cgeneric"))
      nM1 <- model$f$n
    }
    N <- pdim * nM1

    stopifnot(all(lambda>0))
    if(length(lambda)==1) {
      lambda <- rep(lambda, pdim)
    }
    if(length(lambda)!=pdim) {
      stop('"length(lambda)" shold be 1 or p!')
    }

    pcSigmas <- pcParamCheck(
      npars = pdim,
      reference = sigma.prior.reference,
      probability = sigma.prior.probability
    )
    if(dotArgs$debug) {
      print(str(list(pcSigmas=pcSigmas)))
    }

    if(is.null(dotArgs$useINLAprecomp)) {
      dotArgs$useINLAprecomp <- TRUE
    }
    INLAvcheck <- packageCheck(
      name = "INLA",
      minimum_version = "26.12.31")
    if(is.na(INLAvcheck) & dotArgs$useINLAprecomp) {
      dotArgs$useINLAprecomp <- FALSE
      warning("INLA version is old. Setting 'useINLAprecomp = FALSE'!")
      warning("Using the developing internal model!")
      dotArgs$developing <- TRUE
    }
    cmodel <- "inla_cgeneric_Mmodel"
    if(!is.null(dotArgs$developing)) {
      cmodel <- paste0(cmodel, "_dev")
    }

    dotArgs$shlib <- cgeneric_shlib_path(
      package = "INLAtools",
      useINLAprecomp = dotArgs$useINLAprecomp,
      debug = dotArgs$debug)

    ## initial to count the number of parameters
    if(inherits(model, "list")) {
      iniM1 <- cgeneric_get(
        model = model[[1]],
        cmd = "initial")
      if(dotArgs$debug) {
        print(list(iniM1 = iniM1))
      }
      nthM1 <- length(iniM1)
      for(i in 2:length(model)) {
        iniM1 <- cgeneric_get(
          model = model[[i]],
          cmd = "initial")
        if(dotArgs$debug) {
          print(list(iniM1 = iniM1))
        }
        if(length(iniM1)!=nthM1) {
          stop("check number of model parameters for model", i)
        }
      }
    } else {
      iniM1 <- cgeneric_get(
        model = model,
        cmd = "initial")
      if(dotArgs$debug) {
        print(list(iniM1 = iniM1))
      }
      nthM1 <- length(iniM1)
    }
    if((missing(id.param)) || is.null(id.param)) {
      id.param <- 1L
    }
    stopifnot(id.param %in% (1:nthM1)) ## work if nthM1==0
    if(dotArgs$debug) {
      print(list(id.param = id.param))
    }

    if(missing(fixed.model.param)) {
      fixed.model.param <- integer(nthM1)
      value.model.param <- double(nthM1)
    } else {
      value.model.param <- as.double(fixed.model.param)
      value.model.param[is.na(fixed.model.param)] <- 0.0
      fixed.model.param <- 1L-is.na(fixed.model.param)
    }

    ## Q1 graph
    graphM1 <- cgeneric_get(
      model = model,
      cmd = "graph",
      optimize = FALSE)
    ## order it (row wise) as needed later
    oiM1 <- order(graphM1@i)
    graphM1@i <- graphM1@i[oiM1]
    graphM1@j <- graphM1@j[oiM1]
    ugM1 <- upperPadding(graphM1)
    ## indexing
    M1U <- length(ugM1@i)
    idxLowfn <- function(i,j,n,m) {
      il <- which(i<j)
      nl <- length(il)
      idx <- 1:m
      if(nl>0) {
        r <- c(n*i+j, j[il]*n+i[il])
        o <- order(r)
        idx <- c(idx, idx[il])[o]
      }
      return(idx)
    }
    idxM1 <- idxLowfn(ugM1@i, ugM1@j, nM1, M1U)

    M1All <- M1U*2-nM1
    stopifnot(M1All==length(idxM1))

    uGraph <- upperPadding(
      kronecker(matrix(1,pdim,pdim), graphM1))
    M <- M1U*pdim + (M1All * (pdim*(pdim-1)/2))
    stopifnot(M==length(uGraph@i))
    if(dotArgs$debug) {
      cat('M1U:', M1U, "M1All:", M1All, "M:", M, "\n")
    }

    ## output order
    ## internally it compute Q by blocks of size nxn by row
    ## the diagonal blocks have M1U elements
    ## the upper diagonal blocks have M1All elements
    k <- 0
    id0 <- vector("list", pdim)
    if(pdim>1) {
      for(i in 1:(pdim-1)) {
        ok <- order(c(ugM1@i, rep(graphM1@i, pdim-i)))
        id0[[i]] <- k + ok
        k <- max(id0[[i]])
      }
    }
    id0[[pdim]] <- k + 1:M1U

    ## initial data
    retModel <- structure(
      list(
        f = list(
          model = "cgeneric",
          n = as.integer(N),
          cgeneric = structure(
            list(
              model = cmodel,
              shlib = dotArgs$shlib,
              n = as.integer(N),
              debug = as.integer(dotArgs$debug)
            ),
            ## inla.cgeneric is needed to support INLA before August 2025
            class = c("inla.cgeneric.f", "inla.cgeneric")
          )
        )
      ),
      class = c("cgeneric", "inla.cgeneric")
    )
    retModel$f$cgeneric$data <- vector("list", 5L)
    names(retModel$f$cgeneric$data) <- c(
      "ints", "doubles", "characters",
      "matrices", "smatrices")

    ndataM1 <- sapply(model$f$cgeneric$data, length)

    ## append the M1 data

    ## ints
    retModel$f$cgeneric$data$ints <-
      c(list(
        n=as.integer( ### 00
          c(N, M, pdim, mdim,  ## 0 .. 3
            ndataM = c(7, 1, 2, 2, 0), ## 4:8
            nM1, M1U,   ## 9,10
            ndataM1)),  ## 11:15
        debug = as.integer(dotArgs$debug),    ### 01
        idParamOrd = as.integer(id.param-1L), ### 02
        idxM1 = as.integer(idxM1-1L),         ### 03
        ii = uGraph@i,                        ### 04
        jj = uGraph@j,                        ### 05
        order = as.integer(unlist(id0)-1)),   ### 06
        model$f$cgeneric$data$ints)           ### 07

    ## doubles
    if(ndataM1[2]>0) {
      retModel$f$cgeneric$data$doubles <-
        c(list(lambda = as.double(lambda)),
          model$f$cgeneric$data$doubles)
    } else {
      retModel$f$cgeneric$data$doubles <-
        list(lambda = as.double(lambda))
    }

    ## characters
    retModel$f$cgeneric$data$characters <-
      c(list(model = cmodel,
             shlib = dotArgs$shlib),
        model$f$cgeneric$data$characters)

    ## matrices
    mats <- list(fixedParam = c(nthM1, mdim, matrix(as.double(fixed.model.param), nrow = nthM1, ncol = mdim)),
                 valueParam = c(nthM1, mdim, matrix(value.model.param, nrow = nthM1, ncol = mdim)))
    if(ndataM1[4]>0) {
      retModel$f$cgeneric$data$matrices <-
        c(mats, model$f$cgeneric$data$matrices)
    } else {
      retModel$f$cgeneric$data$matrices <- mats

    }

    ## sparse matrices (none added)
    retModel$f$cgeneric$data$smatrices <- model$f$cgeneric$data$smatrices

## setup extraconstr
    Ae <- dotArgs$extraconstr
    if(!is.null(Ae)) {
      stopifnot(all(c("A", "e") %in% names(Ae)))
      stopifnot(ncol(Ae$A)==nM1)
      stopifnot(nrow(Ae$A)==length(Ae$e))
    }
    if((!is.null(Ae)) | (!is.null(model$f$extraconstr))) {
       retModel$f$extraconstr <-
        kronecker_extraconstr(
          Ae, model$f$extraconstr, pdim, nM1)
      if(dotArgs$debug) {
        cat(nrow(model$f$extraconstr),
            " 'extraconstr' built\n")
      }
    }

    ## this is for inlabru mapper system to work
    ## Note: kron(X,Y) gives X-major ordering (the X-index varies slowly, the
    ## Y-index varies fastest), which requires the mappers to be in reverse
    ## order, multi(Y,X):
    Mmapper <- list(n = pdim); class(Mmapper) <- c("bm_index", "bru_mapper")
    retModel$mapper <- multi_generic_model_mapper(
      list(model, Mmapper))

    return(retModel)

  }
