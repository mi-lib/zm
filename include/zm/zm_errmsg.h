/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_errmsg.h
 * \brief error messages.
 * \author Zhidao
 */

#ifndef __ZM_ERRMSG_H__
#define __ZM_ERRMSG_H__

/* NOTE: never include this header file in user programs. */

/* warning message */

#define ZM_WARN_ITERATION                  "iteration unconverged within %d steps"

#define ZM_WARN_BESSEL_UNDEF               "undefined for negative integer"
#define ZM_WARN_VEC_INVALIDSIZE            "invalid vector size, ignored"
#define ZM_WARN_MAT_INVALIDSIZE            "invalid matrix size, ignored"

#define ZM_WARN_VEC_SIZEMISMATCH           "vector has only %d components, while specified size is %d"
#define ZM_WARN_MAT_SIZEMISMATCH           "matrix has only %d components, while specified size is %d"

#define ZM_WARN_MAT_DEST_ROWOVERSIZED      "destination matrix (%d x %d) row-oversized for src matrix (%d x %d) from (%d,%d), truncated"
#define ZM_WARN_MAT_DEST_COLUMNOVERSIZED   "destination matrix (%d x %d) column-oversized for src matrix (%d x %d) from (%d,%d), truncated"
#define ZM_WARN_MAT_SRC_ROWOVERSIZED       "src matrix (%d x %d) row-oversized for destination matrix (%d x %d) from (%d,%d), truncated"
#define ZM_WARN_MAT_SRC_COLUMNOVERSIZED    "src matrix (%d x %d) column-oversized for destination matrix (%d x %d) from (%d,%d), truncated"

#define ZM_WARN_EDGE_ZERO                  "identical ends of an edge"

#define ZM_WARN_VECLIST_EMPTY              "empty vector list assigned"

#define ZM_WARN_LE_ZEROPIVOT               "cannot sweep out by zero pivot"

#define ZM_WARN_NLE_NOROOT                 "probably, equation has no root"

#define ZM_WARN_SEQ_EMPTY                  "empty vector sequence assigned"
#define ZM_WARN_SEQ_STEP                   "too large step index"

#define ZM_WARN_PEX_SIZEMISMATCH           "polynomial expression has only %d components, while specified size is %d"

#define ZM_WARN_INSUFFICIENT_SAMPLES       "maybe insufficient number of samples %d for %d parameters"

#define ZM_WARN_OPT_BADINI                 "probably inadequate initial guess"
#define ZM_WARN_OPT_UNBOUNDED              "the function might be unbounded below"

#define ZM_WARN_ODE_ADAMS1                 "invalid step number %d, modified to 1"
#define ZM_WARN_ODE_ADAMS2                 "step number %d over 12 is not supported, modified"
#define ZM_WARN_ODE_GEAR1                  "invalid step number %d, modified to 1"
#define ZM_WARN_ODE_GEAR2                  "step number %d over 6 may cause instability, modified"

#define ZM_WARN_MVA_NOSILHOUETTE           "silhouette score not computed, need to call zMClusterSilhouetteScore()"

/* error messages */

#define ZM_ERR_ZERODIV                     "cannot divide by zero"
#define ZM_ERR_OUTOFRANGE                  "specified index out of range"

#define ZM_ERR_VEC_NULL                    "null vector assigned"
#define ZM_ERR_VEC_DATA_NULL               "null container assigned to a set of vectors"
#define ZM_ERR_VEC_DATA_EMPTY              "empty set of vectors"
#define ZM_ERR_VEC_DATA_NOT_OWNER          "set of vectors that does not own vectors"
#define ZM_ERR_VEC_DATA_REFERRED           "set of vectors that refers to a container"
#define ZM_ERR_VEC_SIZEMISMATCH            "size mismatch of vectors"
#define ZM_ERR_MAT_SIZEMISMATCH            "size mismatch of matrices"
#define ZM_ERR_MAT_SIZEMISMATCH_VEC        "size mismatch of matrix and vector"
#define ZM_ERR_MAT_SIZEMISMATCH_CVEC       "size mismatch of matrix and complex vector"
#define ZM_ERR_MAT_NOTSQR                  "not a square matrix"
#define ZM_ERR_MAT_NOTSYMMETRIC            "not a symmetric matrix"
#define ZM_ERR_MAT_SINGULAR                "matrix is singular"
#define ZM_ERR_MAT_NOTPOSITIVESEMIDEFINITE "matrix is not positive-semidefinite"
#define ZM_ERR_LE_NONPOSITIVEWEIGHT        "weights have to be positive"
#define ZM_ERR_RICCATI_DIVERGED            "solution of Riccati equation diverged"
#define ZM_ERR_RICCATI_STAGNATED           "residual of Riccati equation stagnated at %g"
#define ZM_ERR_RICCATI_NONSTABILIZING      "solution of Riccati equation converged linearly, which might not be stabilizing"
#define ZM_ERR_RICCATI_UNCONTROLLABLE      "failed to stabilize the system for Riccati equation, which might be uncontrollable"
#define ZM_ERR_RICCATI_HAMILTONIAN         "Hamiltonian matrix of Riccati equation has eigenvalues on the imaginary axis"
#define ZM_ERR_RICCATI_EIGVEC             "eigenvectors of Hamiltonian matrix of Riccati equation are not linearly independent"
#define ZM_ERR_RICCATI_UNSTABILIZABLE     "no stabilizing solution of Riccati equation, where the system might be unstabilizable"

#define ZM_ERR_VEC_SIZENOTFOUND            "vector size not specified"
#define ZM_ERR_MAT_SIZENOTFOUND            "matrix size not specified"

#define ZM_ERR_INVALID_ROW                 "invalid row specified"
#define ZM_ERR_INVALID_COL                 "invalid column specified"
#define ZM_ERR_INVALID_INDEX               "invalid index specified"

#define ZM_ERR_VEC_ZERONORM                "cannot normalize a vector whose norm is zero or not greater than the tolerance"

#define ZM_ERR_CVEC_CONJPAIR_UNABLE        "unable to pair co-conjugate complex numbers."

#define ZM_ERR_INVALID_LOGBASE             "invalid base of logarithm"

#define ZM_ERR_DATA_SIZEMISMATCH           "size mismatch of an array (size=%d) and an index vector (size=%d)"
#define ZM_ERR_DATA_INVALID_WINDOW         "invalid window size %d for a data sequence of size %d"

#define ZM_ERR_FFT_SIZEMISMATCH_VEC        "size mismatch of data vectors %d and %d"
#define ZM_ERR_FFT_SIZEMISMATCH_MAT        "size mismatch of data matrices %dx%d and %dx%d"

#define ZM_ERR_PE_DEFLATED                 "equation deflated"

#define ZM_ERR_SEQ_EMPTY                   "empty vector sequence assigned"
#define ZM_ERR_SEQ_DT_NOTFOUND             "delta time not specified"

#define ZM_ERR_PEX_DIMNOTFOUND             "dimension not specified"
#define ZM_ERR_PEX_INVALID_DIM             "invalid dimension of a polynomial"
#define ZM_ERR_PEX_DIMMISMATCH             "dimension mismatch"
#define ZM_ERR_PEX_EQ_SIZEMISMATCH         "shortage of vector size %d for answers of a %s-order polynomial equation."

#define ZM_ERR_IP_INVALID_TERM             "invalid term for polynomial curve"
#define ZM_ERR_IP_SIZEMISMATCH             "size mismatch of sample point vector"
#define ZM_ERR_IP_TOOSMALLDIM              "dimension %d too small, which has to be at least %d"
#define ZM_ERR_IP_UNKNOWN_METHOD           "unknown method of interpolation: %s"
#define ZM_ERR_IP_NO_METHOD                "no method of interpolation assigned"
#define ZM_ERR_IP_NONPOSITIVE_DT           "not positive time interval %g of the cell %d (counted from 0)"
#define ZM_ERR_IP_TOOFEWPOINTS             "%d points too few, which have to be at least %d"

#define ZM_ERR_IP_TRVELPROF_NEGATIVEDISTANCE   "cannot travel negative distance %g"
#define ZM_ERR_IP_TRVELPROF_NONPOSITIVEMAXVEL  "not positive maximum velocity %g"
#define ZM_ERR_IP_TRVELPROF_INVALID_INITIALVEL "initial velocity %g larger than the maximum velocity %g"
#define ZM_ERR_IP_TRVELPROF_INVALID_TERMVEL    "terminal velocity %g larger than the maximum velocity %g"
#define ZM_ERR_IP_TRVELPROF_NONPOSITIVEACC     "not positive acceleration %g"

#define ZM_ERR_NURBS_INVALID_ORDER         "invalid order for NURBS %d was specified, has to be less than %d"
#define ZM_ERR_NURBS_INVALID_DIFFNUM       "invalid number of differentiation %d was specified, has to be within [0-%d]"
#define ZM_ERR_NURBS_ORDERMISMATCH         "size mismatch of B-spline orders (%d - %d)"
#define ZM_ERR_NURBS_KNOTNUMMISMATCH       "mismatch of number of knots of B-spline parameters (%d - %d)"
#define ZM_ERR_NURBS_KNOTALREADY           "knot already allocated"
#define ZM_ERR_NURBS_CPALREADY             "control point already allocated"
#define ZM_ERR_NURBS_INVALID_CP            "invalid index of control point specified"
#define ZM_ERR_NURBS_INVALID_KNOTSIZE      "the size of knot is %d, must be larger than %d"
#define ZM_ERR_NURBS_INVALID_KNOT          "knot %g to be inserted is out of range [%g,%g]"
#define ZM_ERR_NURBS_INVALID_KNOT_ID       "knot #%d cannot be deleted, has to be within [%d-%d]"
#define ZM_ERR_NURBS_KNOT_MULTIPLICITY     "knot %g cannot be multiplexed more than the order %d"
#define ZM_ERR_NURBS_FIT_NOPOINT           "no points to be fitted"
#define ZM_ERR_NURBS_FIT_INVALID_SIZE      "invalid size of NURBS fitter: dimension = %d, number of points = %d"
#define ZM_ERR_NURBS_FIT_UNCLAMPED         "ends of NURBS cannot be fixed due to unclamped knots"
#define ZM_ERR_NURBS_FIT_INVALID_SAME      "control point #%d cannot be made to coincide with #%d"
#define ZM_ERR_NURBS_FIT_INVALID_REG_COEFF "invalid regularization coefficient %g of NURBS fitter, which has to be non-negative"
#define ZM_ERR_NURBS_FIT_INVALID_PARAM     "parameter %g of a point out of range [%g,%g]"

#define ZM_ERR_INVALID_NUMSAMP             "too many samples %d required out of %d"

#define ZM_ERR_OPT_NOEVALUATOR             "no evaluator assigned"
#define ZM_ERR_OPT_NOINITIALPOINT          "unable to set the initial point"
#define ZM_ERR_OPT_CANNOTFINDSTEP          "unable to compute step length"
#define ZM_ERR_OPT_UNSOLVABLE              "optimal solution doesn't exist"
#define ZM_ERR_OPT_INFINITESOLUTION        "infinite solution exists"
#define ZM_ERR_OPT_NONCONVEX               "cannot solve non-convex QP programs"
#define ZM_ERR_OPT_NONUNIQUE               "solution not uniquely determined"
#define ZM_ERR_OPT_TRAPPED                 "optimization trapped"

#define ZM_ERR_OPT_GA_INVALID_POPULATION   "invalid number of population %d"

#define ZM_ERR_OPT_PSO_INVALID_NUM         "invalid number of particles %d"

#define ZM_ERR_OPT_CMAES_INVALID_NUM       "invalid number of sample points %d"
#define ZM_ERR_OPT_CMAES_INVALID_SIGMA     "invalid initial standard deviation %g"

#define ZM_ERR_OPT_LP2_INVALID_COSTFUNC    "invalid coefficient of cost function. c2 has to be non-zero"
#define ZM_ERR_OPT_LP2_INVALID_CONSTRAINT  "invalid constraint, both coefficients are too small"

#define ZM_ERR_ODE_UNKNOWN_METHOD          "unknown method of ODE solver: %s"

#define ZM_ERR_MVA_INVALID_SIZE            "invalid size of vector for clustering: %d"
#define ZM_ERR_MVA_EMPTYSET                "empty set assigned"
#define ZM_ERR_MVA_NOCOREFUNC              "method not assigned to find core of a cluster"
#define ZM_ERR_MVA_NOERRORFUNC             "method not assigned to compute error between samples"
#define ZM_ERR_MVA_NODISTFUNC              "method not assigned to compute distance between samples"

#define ZM_ERR_TENSOR_SIZE_MISMATCH        "size mismatch of tensors"
#define ZM_ERR_TENSOR_INVALID_TYPE         "unsupported type %d of elements"
#define ZM_ERR_MATH_PARSER_SYNTAX          "syntax error at column %d of a mathematical expression: %s"
#define ZM_ERR_MATH_PARSER_UNKNOWN_FUNC    "unknown function %s at column %d of a mathematical expression"
#define ZM_ERR_MATH_PARSER_ARGC            "function %s takes %d argument(s), but %d given"
#define ZM_ERR_MATH_PARSER_CONST           "constant %s cannot be assigned"
#define ZM_ERR_MATH_PARSER_UNDEF_VAR       "variable %s is referred without a value"
#define ZM_ERR_MATH_PARSER_FACTORIAL       "factorial of %g is undefined"
#define ZM_ERR_MATH_PARSER_NO_EXPR         "no mathematical expression to evaluate"
#define ZM_ERR_MATH_PARSER_INVALID_NAME    "invalid name of a variable: %s"
#define ZM_ERR_MATH_PARSER_INVALID_FUNC    "invalid user function: %s"
#define ZM_ERR_MATH_PARSER_BUILTIN_FUNC    "built-in function %s cannot be replaced"
#define ZM_ERR_TENSOR_READ                 "failed to read a tensor"
#define ZM_ERR_TENSOR_WRITE                "failed to write a tensor"
#define ZM_ERR_TENSOR_RING_INVALID_LEN     "invalid length %d of a ring buffer"
#define ZM_ERR_TENSOR_RING_UNALLOCATED     "ring buffer is not allocated"
#define ZM_ERR_GNG_SAMPLE                  "sampler failed or did not generate two different samples"

#define ZM_ERR_FATAL                       "fatal error! - please report to the author"

#endif /* __ZM_ERRMSG_H__ */
