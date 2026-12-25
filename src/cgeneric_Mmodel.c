/* cgeneric_Mmodel.c
 */

#include <assert.h>
#include <strings.h>
#include <string.h>
#include <stdlib.h>
#include "INLAtools.h"

typedef struct {
	inla_cgeneric_data_tp *dataM1;
#if defined(INLA_WITH_EXTERNAL_PACKAGES)
  lt_dlhandle handleM1;
  int ltdl_cgMm;
#else
	void *handleM1;
#endif
	inla_cgeneric_func_tp *modelM1_func;
	int nthM1;
} cache_tp;


#if defined(INLA_WITH_EXTERNAL_PACKAGES)
// Force the compiler to keep this symbol even with aggressive LTO enabled
__attribute__((used)) __attribute__((visibility("default")))
#       if defined(__cplusplus)
extern "C"
#       endif
#endif

double *inla_cgeneric_Mmodel_dev(inla_cgeneric_cmd_tp cmd, double *theta, inla_cgeneric_data_tp *data) {
   return inla_cgeneric_Mmodel(cmd, &theta[0], &data[0]);
}

double *inla_cgeneric_Mmodel(inla_cgeneric_cmd_tp cmd, double *theta, inla_cgeneric_data_tp *data)
{

  double *retM1 = NULL;			// to store output from M1.
  double *ret = NULL;				// to return;

  // Model p outputs X from mixing m <= p processes U as
  //      X = \Lambda U
  // \Lambda: a p-times-m matrix.
  // This is done by setting a square p-times-p matrix W:
  //   - first m columns are \Lambda
  //   - last p-m columns are filled with zeros and a p-m diagonal as
  //           | exp(\theta_l), if  i=j and j<m+1, l = m(i-1)+j
  //  W[i,j] = |     \theta_l , if    0<j<m+1    , l = m(i-1)+j
  //           |       \delta , if  j>m and i=j
  //           |         0    , if  j>m and i \neq j
  //  W'W is the cross-covariance matrix.
  //
  // Parameter vector:
  //    theta[0, ..., m, m+1, ..., m*p, m*p+1, ..., m*p+q*m]
  // The first m*p parameters define \Lambda
  // The last  m*q parameters define  Q_1, ..., Q_m
  //
  // For Q_j is built from the same model M1 with q parameters
  // Order one of the q parameters as
  //  r_j = \sum_{k=j}^m exp(theta[m*p+(q-1)*j+k])
  //
  // Let the (set of) N dimensional cgeneric model(s) used to build
  //  Q_u = bdiag(Q_1, ..., Q_m) used to build the resulting precision as
  //   Q = [ W \otimes I_N ] \otimes Q_u \otimes [ W' \otimes I_N ]
  //
  // cmd: length 1 string
	// theta: {nthW, theta[dCache->nthM1]}
	// data:
	// dataM1->ints[0]->ints[0...15] contains
	//  [N, M, p, m, ni, nd, nc, nm, nsm,
	//   nM1, MM1, niM1, ndM1, ncM1, nmM1, nsM1]
	int N = data->ints[0]->ints[0];   // M-model size, equal K times nM1
	int M = data->ints[0]->ints[1];   // non-zeros (diagonal + upper) Q
	int pdim = data->ints[0]->ints[2]; // output model dimension
	int mdim = data->ints[0]->ints[3]; // latent model components
	int ndi = data->ints[0]->ints[4]; //  data->ints[ndi] point to ints for M1
	int ndd = data->ints[0]->ints[5]; //  data->doubles[ndd] point to doubles for M1
	//int ndc = data->ints[0]->ints[6]; //  data->chars[ndc] point to chars for M1
	int ndm = data->ints[0]->ints[7]; //  data->mats[ndm] point to mats for M1
	int ndsm = data->ints[0]->ints[8]; //  data->smats[ndsm] point to smats for M1
	int nM1 = data->ints[0]->ints[9]; // the size of the M1 model
	int M1U = data->ints[0]->ints[10]; // number of non-zeros in the upper side of Q_j
	assert(data->n_chars > 3);
	int nthW = pdim * mdim;

//	printf("N(%d) M(%d) p(%d) m(%d) %d %d %d %d %d %d\n",
  //      N, M, pdim, mdim, ndi, ndd, ndm, ndsm, nM1, M1U);

	if (!(data->cache)) {
#ifdef _OPENMP
#pragma omp critical (Name_5bd4b7198feb5550e84446518f2c9f8c52c4b058)
#endif
		if (!(data->cache)) {
		  assert(!strcasecmp(data->ints[0]->name, "n"));
		  assert(!strcasecmp(data->ints[2]->name, "idParamOrd"));
		  assert(!strcasecmp(data->ints[3]->name, "idxM1"));
		  assert(!strcasecmp(data->ints[4]->name, "ii"));
		  assert(!strcasecmp(data->ints[5]->name, "jj"));
			cache_tp *dCache = Calloc(1, cache_tp);
#if defined(INLA_WITH_EXTERNAL_PACKAGES)
			dCache->ltdl_cgMm = 0;
#endif
			dCache->dataM1 = Calloc(1, inla_cgeneric_data_tp);

			dCache->dataM1->n_ints = data->ints[0]->ints[11];
			dCache->dataM1->ints = &data->ints[ndi];
			dCache->dataM1->n_doubles = data->ints[0]->ints[12];;
			if (dCache->dataM1->n_doubles > 0) {
				dCache->dataM1->doubles = &data->doubles[ndd];
			}
			dCache->dataM1->n_chars = data->ints[0]->ints[13];
			if (dCache->dataM1->n_chars > 0) {
				dCache->dataM1->chars = &data->chars[2]; // first 2 are for Mmodel
			}
			dCache->dataM1->n_mats = data->ints[0]->ints[14];
			if (dCache->dataM1->n_mats > 0) {
				dCache->dataM1->mats = &data->mats[ndm];
			}
			dCache->dataM1->n_smats = data->ints[0]->ints[15];
			if (dCache->dataM1->n_smats > 0) {
				dCache->dataM1->smats = &data->smats[ndsm];
			}
#if defined(INLA_WITH_EXTERNAL_PACKAGES)
			dCache->modelM1_func = (inla_cgeneric_func_tp *) inla_cgeneric_mapper(&dCache->dataM1->chars[0]->chars[0]);
			if(!dCache->modelM1_func) { // not in main INLA program, use from the shlib
			  if (dCache->ltdl_cgMm == 0) {
			    if(lt_dlinit() != 0) {
			      fprintf(stderr,"\n\n\t*** ERROR *** Failed to start libltdl:\n %s\n\n", lt_dlerror());
			      abort();
			    }
			  }
			  dCache->ltdl_cgMm = 1;
			  dCache->handleM1 = lt_dlopen(&dCache->dataM1->chars[1]->chars[0]);
			  if (!dCache->handleM1) {
			    fprintf(stderr,"\n\n\t*** ERROR *** Failed to load shared library '%s':\n\n%s\n\n",
               &dCache->dataM1->chars[1]->chars[0], lt_dlerror());
			    abort();
			  }
			  *(void **)(&dCache->modelM1_func) =
			    lt_dlsym(dCache->handleM1, &dCache->dataM1->chars[0]->chars[0]);
			  if(!dCache->modelM1_func){
			    lt_dlclose(dCache->handleM1);
			  }
			}
			assert(dCache->modelM1_func && "modelM1_func not found");
#else
			if(dCache->dataM1->ints[1]->ints[0]) {
			  Rprintf("M1 shlib: %s\n", &dCache->dataM1->chars[1]->chars[0]);
			}
			dCache->handleM1 = dlopen(&dCache->dataM1->chars[1]->chars[0], RTLD_LAZY);
			if (!dCache->handleM1) {
			  Rprintf("M1 shlib: %s\n", &dCache->dataM1->chars[1]->chars[0]);
			  Rf_error("Failed to load shared library '%s':\n %s\n",
              &dCache->dataM1->chars[1]->chars[0], dlerror());
				exit(1);
			} else {
			  if(dCache->dataM1->ints[1]->ints[0]) {
			    Rprintf("The shlib is loaded\n");
			  }
			}
			if(dCache->dataM1->ints[1]->ints[0]) {
			  Rprintf("Getting symbol  %s\n", &dCache->dataM1->chars[0]->chars[0]);
			}
			*(void **)(&dCache->modelM1_func) = dlsym(dCache->handleM1, &dCache->dataM1->chars[0]->chars[0]);
			//			const char *error = NULL;
			if (!dCache->modelM1_func) {
			  Rprintf("M1 symbol: %s\n", &dCache->dataM1->chars[0]->chars[0]);
			  Rprintf("M1 shlib: %s\n", &dCache->dataM1->chars[1]->chars[0]);
			  Rf_error("Fail to get %s\n%s\n", &dCache->dataM1->chars[0]->chars[0], dlerror());
			  exit(1);
			}

#endif
			// get the number of parameters of M1
			double *ret = dCache->modelM1_func(INLA_CGENERIC_INITIAL, NULL, dCache->dataM1);
			dCache->nthM1 = (int) ret[0];
			Free(ret);
			data->cache = (void *) dCache;
		}
	}

	assert(data->cache);
	cache_tp *dCache = (cache_tp *) data->cache;

	int i, j, k, kk, K=pdim;
	int K2 = K*K;
	int info, ipiv[pdim];
	int nthM1 = dCache->nthM1;
	int nparamsM1 = nthM1 * mdim;
	int qUnk = nparamsM1;
	double thetaM1[nparamsM1+1]; // just to not have it as length 0
	double rawth, daux, logJac = 0.0;
	double W[K2], Ww[K2], iW[K2]; // W, copy and W^{-1}
	if(theta) {
/*
	  printf("theta for W\n");
	  for(i=0; i<nthW; i++) {
	    printf("%d %2.6f \n", i, theta[i]);
	  }
	  printf("theta for M1 params\n");
	  for(i=0; i<nparamsM1; i++) {
	    printf("%d %2.6f \n", nthW+i, theta[nthW+i]);
	  } */

//printMat(theta, pdim, mdim, "theta\n");

	  k = 0; kk = 0;
	  for(i=0; i<pdim; i++) {
	    for(j=0; j<pdim; j++) {
	      if(j<mdim) {
	        if(j==i) {
	          W[kk] = exp(theta[k++]);
	        } else {
	          W[kk] = theta[k++];
	        }
	      } else {
	        if(j==i) {
	          W[kk] = 0.001;
	        } else {
	          W[kk] = 0.0;
	        }
	      }
	      Ww[kk] = W[kk]; // copy of W to use for W^{-1}
	      if(i==j) {
	        iW[kk++] = 1.0;
	      } else {
	        iW[kk++] = 0.0;
	      }
	    }
	  }

	  // compute W^{-1}
	  dgesv_(&K, &K, &Ww[0], &K, &ipiv[0], &iW[0], &K, &info, F_ONE);
//	  printMat(W, K, K, "W:\n");
	//  printMat(iW, K, K, "inverse of W:\n");

	// For Q_j is built from the same model M1 with q parameters
	// Order one of the q parameters as
	//  r_j = \sum_{k=j}^m exp(theta[m*p+(q-1)*j+k])
	  kk=0;
	  for(j=0; j<mdim; j++) {
	    for(i=0; i<nthM1; i++) {
	      if(data->mats[0]->x[kk]>0) {
	        qUnk--;
	        thetaM1[kk] = data->mats[1]->x[kk];
	      } else {
	        thetaM1[kk] = theta[k++];
	      }
	      kk++;
	    }
	  }
	  //printMat(thetaM1, mdim, nthM1, "thetaM1\n");
	  daux = 0.0;
	  for(i=mdim-1; (i>=0) && (nthM1>0); i--) {
	    k = i*nthM1 + data->ints[2]->ints[0];
	    rawth = thetaM1[k];
	    daux += exp(rawth);
	    thetaM1[k] = log(daux);
	    if(!(data->mats[0]->x[k]>0)) {
	      logJac += rawth - thetaM1[k];
	    }
	  }
//	  printMat(thetaM1, mdim, nthM1, "thetaM1\n");

	}

	switch (cmd) {
	case INLA_CGENERIC_VOID:
	{
		assert(!(cmd == INLA_CGENERIC_VOID));
		break;
	}

	case INLA_CGENERIC_GRAPH:
	{

		ret = Calloc(2 + 2 * M, double);
		assert(ret);
		ret[0] = N;
		ret[1] = M;

		for (i = 0; i < M; i++) {
			ret[2 + i] = data->ints[4]->ints[i];
		}
		for (i = 0; i < M; i++) {
			ret[2 + M + i] = data->ints[5]->ints[i];
		}

		break;
	}

	case INLA_CGENERIC_Q:
	{
		ret = Calloc(2 + M, double);
		assert(ret);
//		memset(ret+2, 0.0, M*sizeof(double));
		ret[0] = -1;				       /* REQUIRED */
		ret[1] = M;
		double *Qsum = NULL, *qM1ex = NULL;
		Qsum = Calloc(M, double);
		memset(Qsum, 0.0, M * sizeof(double));

		int i1, i2, ithetak=0, M1e=M1U*2-nM1;
		qM1ex = Calloc(M1e, double);
		double iwk[K], iWk2[K*K];

		if(0) {

		  for (int j = 0; j < K; j++) {
		    retM1 = dCache->modelM1_func(INLA_CGENERIC_Q, &thetaM1[ithetak], dCache->dataM1);
		    ithetak += nthM1;
		    addRowKroneckerU(K, M1U, M1e, &data->ints[3]->ints[0], iW + (size_t)j * K, &retM1[0], &Qsum[0]);
		    free(retM1);
		    retM1 = NULL;
		  }

		} else {

		  for(i=0; i<K; i++) {

		    // column iW[,k]
		    k = i*K;
		    for(i1=0; i1<K; i1++) {
		      iwk[i1] = iW[k++];
//		      k += K;
		    }

		    // compute iW[,k] iW[,k]'
		    kk = 0;
		    for(i1=0; i1<K; i1++) {
		      for(i2=0; i2<K; i2++) {
		        iWk2[kk++] = iwk[i1] * iwk[i2];
		      }
		    }

		    if(i<mdim) {
		      retM1 = dCache->modelM1_func(INLA_CGENERIC_Q, &thetaM1[ithetak], dCache->dataM1);
		      ithetak += nthM1;
		    } else { // Q_i = I: diagonal entries appear once in idxM1
		      retM1 = Calloc(2 + M1U, double);
		      for(i1=0; i1<M1e; i1++) retM1[2 + data->ints[3]->ints[i1]] += 1.0;
		      for(i1=0; i1<M1U; i1++) retM1[2 + i1] = (retM1[2 + i1]==1.0) ? 1.0 : 0.0;
		    }

		    uQ2Uexpand(&M1e, &data->ints[3]->ints[0], &retM1[2], &qM1ex[0]);
		    if(i==0) {
		      MuQ2kroneckerU(&K, &nM1, &M1U, &M1e,
                       &iWk2[0], &retM1[2], &qM1ex[0], &Qsum[0]);
		    } else {
		      addMuQ2kroneckerU(&K, &nM1, &M1U, &M1e,
                          &iWk2[0], &retM1[2], &qM1ex[0], &Qsum[0]);
		    }
		    free(retM1);
		    retM1 = NULL;
		  }
		}

		for(i=0; i<M; i++) {
		  ret[2+i] = Qsum[data->ints[6]->ints[i]];
		}
		Free(Qsum);

		break;
	}

	case INLA_CGENERIC_MU:
	{
		// return (N, mu)
		// if N==0 then mu is not needed as its taken to be mu[]==0
		ret = Calloc(1, double);
		assert(ret);
		ret[0] = 0;
		break;
	}

	case INLA_CGENERIC_INITIAL:
	{
		// return c(M, initials)
		// where M is the number of hyperparameters

		retM1 = dCache->modelM1_func(INLA_CGENERIC_INITIAL, NULL, dCache->dataM1);

		ret = Calloc(1 + nthW + qUnk, double);
		assert(ret);
		ret[0] = nthW + qUnk;

		// initials for W
		for(i=0; i<nthW; i++) {
		  ret[1+i] = 1.0; // w[-i]/w[i] assuming all equal
		}

		// same initials for each instance
		if(dCache->nthM1>0) {
		  k = nthW+1;
		  for(i=0; i<mdim; i++) {
		    for(j=0; j<nthM1; j++) {
		      if(!(data->mats[0]->x[i*nthM1+j]>0)) ret[k++] = retM1[1+j];
		    }
		  }
		}

		break;
	}

	case INLA_CGENERIC_LOG_NORM_CONST:
	{
		break;
	}

	case INLA_CGENERIC_LOG_PRIOR:
	{
		// return c(LOG_PRIOR)
		ret = Calloc(1, double);
		assert(ret);
		ret[0] = logJac;
		// collect prior from the models for each Q_k
		if(qUnk>0) {
		  for(i=0; i<K; i++) {
		    retM1 = dCache->modelM1_func(INLA_CGENERIC_LOG_PRIOR, &thetaM1[i*nthM1], dCache->dataM1);
		    //printf("p%d: %f ", i, retM1[0]);
		    ret[0] += retM1[0];
		    Free(retM1);
		  }
		}
		// prior for W
		// prior for W[i,j], j<m: N(0, lambda_i), half-normal if i==j
		for(i=0; i<pdim; i++) {
		  double lam = data->doubles[0]->doubles[i];
		  for(j=0; j<mdim; j++) {
		    double w = W[i*pdim+j];
		    ret[0] += -0.5*(log(2.0*M_PI*lam) + SQR(w)/lam);
		    if(i==j) ret[0] += log(2.0) + log(w); // log(w) is the Jacobian of exp()
		  }
		}
		break;
	}

	case INLA_CGENERIC_QUIT:
	{
	  dCache->modelM1_func(INLA_CGENERIC_QUIT, NULL, dCache->dataM1);
	  Free(dCache->dataM1);
#if defined(INLA_WITH_EXTERNAL_PACKAGES)
	  if(dCache->ltdl_cgMm>0) {
	    if(dCache->handleM1) {
	      lt_dlclose(dCache->handleM1);
	    }
	  }
#else
	  if(dCache->handleM1) {
	    dlclose(dCache->handleM1);
	  }
#endif
		// Free(dCache);
		Free(data->cache);
	}
	default:
		break;
	}

	// strictly speaking, free(NULL) is undefined, so you have to do it properly: see macro on top
	if(retM1)
	  Free(retM1);

	return (ret);
}
