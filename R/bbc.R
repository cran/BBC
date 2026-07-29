bbc <- function(predictions, target, metric = "auc", conf = 0.95, B = 1000) {

  dm <- dim(predictions)
  n <- dm[1]    ;    p <- dm[2]
  out.perf <- numeric(B)

  if ( metric == "auc" ) {
    target <- as.numeric( as.factor(target) ) - 1
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <- Rfast::colaucs(target[ind], predictions[ind, ])
      poio <- which.max(in.perf)
      out.perf[i] <- Rfast::auc(target[-ind], predictions[-ind, poio])
    }

  } else if ( metric == "fscore" ) {
    target <- as.numeric( as.factor(target) ) - 1
    in.perf <- numeric(p)
    for (i in 1:B) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      for ( j in 1:p ) {
        tab <- table(target[ind], predictions[ind, j])
	  if ( sum( dim(tab) ) < 4 ) {
	    in.perf[j] <- 0.5
	  } else {
          prec <- tab[2, 2]/(tab[2, 2] + tab[1, 2])
          rec <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
          in.perf[j] <- prec * rec / (prec + rec)
        }
      }
      poio <- which.max(in.perf)
      tab <- table(target[-ind], predictions[-ind, poio])
      if ( sum( dim(tab) ) < 4 ) {
        out.perf[i] <- NA
      } else {
        prec <- tab[2, 2]/(tab[2, 2] + tab[1, 2])
        rec <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
        out.perf[i] <- 2 * prec * rec / (prec + rec)
      }
    }

  } else if ( metric == "euclid_sens.spec" ) {
    target <- as.numeric( as.factor(target) ) - 1
    in.perf <- numeric(p)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      for (j in 1:p) {
        tab <- table(target[ind], predictions[ind, j])
	  if ( sum( dim(tab) ) < 4 ) {
	    in.perf[j] <- 0.5
	  } else {
          spec <- tab[1, 1]/(tab[1, 1] + tab[1, 2])
          sens <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
          in.perf[j] <- sqrt( (1 - sens)^2 + (1 - spec)^2 )
	  }
      }
      poio <- which.max(in.perf)
      tab <- table(target[-ind], predictions[-ind, poio])
      if ( sum( dim(tab) ) < 4 ) {
        out.perf[i] <- NA
      } else {
        spec <- tab[1, 1]/(tab[1, 1] + tab[1, 2])
        sens <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
        out.perf[i] <- sqrt( (1 - sens)^2 + (1 - spec)^2 )
      }
    }

  } else if ( metric == "spec" ) {
    target <- as.numeric( as.factor(target) ) - 1
    in.perf <- numeric(p)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      for (j in 1:p) {
        tab <- table(target[ind], predictions[ind, j])
	  if ( sum( dim(tab) ) < 4 ) {
	    in.perf[j] <- 0.5
	  } else  in.perf[j] <- tab[1, 1]/(tab[1, 1] + tab[1, 2])
      }
      poio <- which.max(in.perf)
      tab <- table(target[-ind], predictions[-ind, poio])
      if ( sum( dim(tab) ) < 4 ) {
        out.perf[i] <- NA
      } else {
        out.perf[i] <- tab[1, 1]/(tab[1, 1] + tab[1, 2])
      }
    }

  } else if ( metric == "sens" ) {
    target <- as.numeric( as.factor(target) ) - 1
    in.perf <- numeric(p)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      for (j in 1:p) {
        tab <- table(target[ind], predictions[ind, j])
	  if ( sum( dim(tab) ) < 4 ) {
	    in.perf[j] <- 0.5
	  } else  in.perf[j] <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
      }
      poio <- which.max(in.perf)
      tab <- table(target[-ind], predictions[-ind, poio])
      if ( sum( dim(tab) ) < 4 ) {
        out.perf[i] <- NA
      } else {
        out.perf[i] <- tab[2, 2] / (tab[2, 2] + tab[2, 1])
      }
    }

  } else if ( metric == "acc" ) {
    target <- as.numeric( as.factor(target) ) - 1
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <- Rfast::colmeans( predictions[ind, ] == target[ind] )
      poio <- which.max(in.perf)
      out.perf[i] <- mean( predictions[-ind, poio] == target[-ind] )
    }

  } else if ( metric == "acc_multinom" ) {
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <- Rfast::colmeans( predictions[ind, ] == target[ind] )
      poio <- which.max(in.perf)
      out.perf[i] <- mean( predictions[-ind, poio] == target[-ind] )
    }

  } else if ( metric == "mse" ) {
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <-  - Rfast::colmeans( (predictions[ind, ] - target[ind])^2 )
      poio <- which.max(in.perf)
      out.perf[i] <-  - mean( (predictions[-ind, poio] - target[-ind])^2 )
    }

  } else if ( metric == "pve" ) {
    co <- length(target) - 1
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <- 1 - Rfast::colsums( (predictions[ind, ] - target[ind])^2 ) / ( co * Rfast::Var(target[ind]) )
      poio <- which.max(in.perf)
      out.perf[i] <-  1 - sum( (predictions[-ind, poio] - target[-ind])^2 ) / ( co * Rfast::Var(target[-ind]) )
    }

  } else if ( metric == "ord_mae" ) {
    target <- as.numeric(target)
  	for (i in 1:dim(predictions)[2] ) 	predictions[, i] <- as.numeric(predictions[, i])
	  predictions <- as.matrix(predictions)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <-  - Rfast:: colmeans( abs(predictions[ind, ] - target[ind]) )
      poio <- which.max(in.perf)
      out.perf[i] <-  - mean( abs(predictions[-ind, poio] - target[-ind]) )
    }

  } else if ( metric == "mae" ) {
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <-  - Rfast::colmeans( abs(predictions[ind, ] - target[ind]) )
      poio <- which.max(in.perf)
      out.perf[i] <-  - mean( abs(predictions[-ind, poio] - target[-ind]) )
    }

  } else if ( metric == "ci" ) {
    in.perf <- numeric(p)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      #for (j in 1:p)   in.perf[j] <- survival::survConcordance(target[ind, ] ~ predictions[ind, j])$concordance
      for (j in 1:p)   in.perf[j] <- 1 - Hmisc::rcorr.cens(target[ind, ], predictions[ind, j])[1]
      poio <- which.max(in.perf)
      #out.perf[i] <- survival::survConcordance(target[-ind, ] ~ predictions[-ind, poio])$concordance
      out.perf[i] <- Hmisc::rcorr.cens(target[-ind, ], predictions[-ind, poio])[1]
    }

  } else if ( metric == "ciwr" ) {
    in.perf <- numeric(p)
    for ( i in 1:B ) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      #for (j in 1:p)   in.perf[j] <- 1 - survival::survConcordance(target[ind, ] ~ predictions[ind, j])$concordance
      for (j in 1:p)   in.perf[j] <- Hmisc::rcorr.cens(target[ind, ], predictions[ind, j])[1]
      poio <- which.max(in.perf)
      #out.perf[i] <- 1 - survival::survConcordance(target[-ind, ] ~ predictions[-ind, poio])$concordance
      out.perf[i] <- Hmisc::rcorr.cens(target[-ind, ],predictions[-ind, poio])[1]
    }

  } else if ( metric == "poisdev" ) {
    in.perf <- numeric(p)
    for (i in 1:B) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <-  - Rfast::colsums( target[ind] * log(target[ind] / predictions[ind, ]), na.rm = TRUE )
      poio <- which.max(in.perf)
      out.perf[i] <-  - 2 * sum( target[-ind] * log(target[-ind] / predictions[-ind, poio]), na.rm = TRUE )
    }

  } else if ( metric == "binomdev" ) {
    in.perf <- numeric(p)
    ya <- target[, 1]     ;    N <- target[, 2]
    yb <- N - ya
    esta <- predictions     ;    estb <- N - esta
    for (i in 1:B) {
      ind <- rangen::Sample.int(n, n, replace = TRUE)
      in.perf <-  - Rfast::colsums( ya[ind] * log(ya[ind] / esta[ind, ]), na.rm = TRUE ) - Rfast::colsums( yb[ind] * log(yb[ind] / estb[ind, ]), na.rm = TRUE )
      poio <- which.max(in.perf)
      out.perf[i] <-  - 2 * sum( ya[-ind] * log(ya[-ind] / esta[-ind, poio]), na.rm = TRUE ) - 2 * sum( yb[-ind] * log(yb[-ind] / estb[-ind, poio]), na.rm = TRUE )
    }

  } ## end  if (metric == " ") {
  a <- 0.5 * (1 - conf )
  ci <- quantile(out.perf, probs = c(a, 1 - a), na.rm = TRUE )
  list(out.perf = out.perf, bbc.perf = mean(out.perf, na.rm = TRUE), ci = ci )

}

