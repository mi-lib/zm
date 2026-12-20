/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode2 - ordinary differential equation quadrature:
 * second-order ordinary differential equation solver.
 */

#ifndef __ZM_ODE2_H__
#define __ZM_ODE2_H__

/* NOTE: never include this header file in user programs. */

ZDECL_STRUCT( zODE2 );

/*! \struct zODE2Com
 *! \brief common methods of a second-order ordinary differential equation solver.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zODE2Com ){
  const char *typestr; /*!< \brief identifier of the method */
  zODE2 *(* create)(zODE2*,int,int,zVec (*)(double,zVec,zVec,void*,zVec));
  void (* destroy)(zODE2*);
  zVec (* update)(zODE2*,double,zVec,zVec,double,void*);
  void (* init_history)(zODE2*,double,zVec,zVec,void*); /* only for methods with history */
  zVec (* create_history)(zODE2*,double*,zVec,zVec,double,void*); /* only for methods with history */
};

/*! \struct zODE2
 *! \brief second-order ordinary differential equation quadrature class
 *
 * In C++, zODE2() initializes a solver, and zODE2(str, dim, num, f) also assigns the method identified by
 * \a str (see zODE2QueryAssign()) and creates the solver (see zODE2Create()). The latter throws
 * std::invalid_argument if \a str is not a valid identifier or \a dim is not positive, and std::bad_alloc
 * if it fails to create the solver. The destructor destroys the solver. A solver can be neither copied nor
 * moved. queryAssign() destroys the previous solver in advance. create() also destroys the previous solver
 * in advance, while the method is kept. typestr() is the
 * identifier of the assigned method, or the null pointer if no method is assigned. For a first-order
 * method, it is the identifier of the first-order method. The other methods return the same with the
 * corresponding functions.
 */
ZDEF_DECLED_STRUCT( __ZM_CLASS_EXPORT, zODE2 ){
  zVec (* f)(double,zVec,zVec,void*,zVec); /* differential function */
  const zODE2Com *com; /* methods */
  zVec (* cat_dis)(zVec,double,zVec,zVec,void*);
  zVec (* cat_vel)(zVec,double,zVec,zVec,void*);
  zVec (* sub_dis)(zVec,zVec,zVec,void*);
  zVec (* sub_vel)(zVec,zVec,zVec,void*);
  void *util;  /* workspace for utility */
  zODE _ode;   /* need for regular solution */
  zVec _x, _v, _a; /* working memory */
#ifdef __cplusplus
  zODE2();
  zODE2(const char *str, int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec));
  zODE2(const zODE2 &) = delete;
  zODE2 &operator=(const zODE2 &) = delete;
  ~zODE2();
  zODE2 *queryAssign(const char *str);
  void assignFunc(zVec (* catf1)(zVec,double,zVec,zVec,void*)=NULL, zVec (* catf2)(zVec,double,zVec,zVec,void*)=NULL, zVec (* subf1)(zVec,zVec,zVec,void*)=NULL, zVec (* subf2)(zVec,zVec,zVec,void*)=NULL);
  const char *typestr() const;
  zODE2 *create(int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec));
  void destroy();
  zVec update(double t, zVec x, zVec v, double dt, void *util=NULL);
  void initHistory(double t, zVec x, zVec v, void *util=NULL);
  zVec createHistory(double *t, zVec x, zVec v, double dt, void *util=NULL);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize a second-order ODE solver. */
#define zODE2Init(ode) do{ \
  (ode)->f = NULL; \
  (ode)->com = NULL; \
  (ode)->cat_dis = NULL; \
  (ode)->cat_vel = NULL; \
  (ode)->sub_dis = NULL; \
  (ode)->sub_vel = NULL; \
  (ode)->util = NULL; \
  zODEInit( &(ode)->_ode ); \
  (ode)->_x = (ode)->_v = (ode)->_a = NULL; \
} while(0)

/*! \brief assign concatenation and subtraction functions to a second-order ODE solver. */
__ZM_EXPORT void zODE2AssignFunc(zODE2 *ode, zVec (* catf1)(zVec,double,zVec,zVec,void*), zVec (* catf2)(zVec,double,zVec,zVec,void*), zVec (* subf1)(zVec,zVec,zVec,void*), zVec (* subf2)(zVec,zVec,zVec,void*));

/*! \brief assign a second-order ordinary differential equation quadrature.
 *
 * zODE2QueryAssign() assigns a numerical solver for a second-order ordinary differential equation to
 * \a ode. \a str is an identifier of the method, where upper and lower cases are distinguished.
 * "Symplectic" and "Leapfrog" are the particular methods for second-order differential equations.
 * An identifier of a method of first-order ordinary differential equation (see zODEQueryAssign()) is
 * also available, by which the second-order equation is solved as a first-order equation of the pair of
 * the displacement and the velocity by the method.
 * A solver created with a method has to be destroyed by zODE2Destroy() before another method is assigned.
 * It also assigns the default concatenation and subtraction functions of vectors to \a ode, which can be
 * replaced by zODE2AssignFunc() afterward.
 *
 * zODE2Assign() and zODE2AssignRegular() are obsolete macros to be removed. zODE2Assign() with "Regular"
 * has to be followed by zODE2AssignRegular() with an identifier of a first-order method, where the
 * identifiers are given without quotations.
 * \return
 * zODE2QueryAssign() returns a pointer \a ode, or the null pointer if \a str is not an identifier of an
 * available method.
 * \sa
 * zODEQueryAssign, zODE2Create, zODE2Destroy, zODE2Update, zODE2InitHistory, zODE2CreateHistory
 */
__ZM_EXPORT zODE2 *zODE2QueryAssign(zODE2 *ode, const char *str);
#define zODE2Assign(ode,type,catf1,catf2,subf1,subf2) do{ \
  zODE2QueryAssign( ode, #type ); \
  zODE2AssignFunc( ode, catf1, catf2, subf1, subf2 ); \
} while(0)

/*! \brief create, destroy and update a second-order ordinary differential equation quadrature.
 *
 * zODE2Create() creates a numerical solver for a second-order ordinary differential equation \a ode.
 * \a dim is the size of vector to be integrated.
 * \a num is passed to zODECreate() for a first-order method, namely, it is a step number of differential vector history for "Adams" and "Gear", or the
 * maximum number of iterations to solve the nonlinear equation for "BEuler", "TR", "Gauss" and "Radau".
 * See zODECreate(). It is ignored by "Symplectic" and "Leapfrog".
 * \a f is a pointer to a function which returns the second-order differential vector at the time \a t and
 * the state \a x and \a dx by calling \a f(\a t, \a x, \a dx, \a p, \a ddx), where \a ddx is a vector to
 * store the resultant.
 * \a p is for programmer s utility to attach any type of data chunk.
 *
 * zODE2Destroy() destroys an instance \a ode, while the assigned method is kept. It can be called anytime
 * after \a ode is initialized by zODE2Init(), and more than once.
 *
 * zODE2Update() updates a given vector \a x and \a dx destructively
 * by \a ode. \a t is the time and \a dt is the quantized integration
 * time step, which has to be nonzero.
 * \return
 * zODE2Create() returns a pointer \a ode if it it succeeds, or the null pointer otherwise.
 * It also returns the null pointer if no method is assigned.
 *
 * zODE2Destroy() returns no value.
 *
 * zODE2Update() returns a pointer \a x, or the null pointer without updating \a x and \a dx if \a dt is
 * zero. For a first-order method, it also returns the null pointer if zODEUpdate() of the first-order ODE
 * solver fails (see zODEUpdate()), where \a x and \a dx are not updated.
 * \sa
 * zODE2QueryAssign, zODECreate, zODEDestroy, zODEUpdate
 */
#define zODE2Create(ode,dim,num,f)     ( (ode)->com && (ode)->com->create ? (ode)->com->create( ode, dim, num, f ) : NULL )
__ZM_EXPORT void zODE2Destroy(zODE2 *ode);
#define zODE2Update(ode,t,x,v,dt,util) ( (dt) == 0 ? NULL : (ode)->com->update( ode, t, x, v, dt, util ) )

/*! \brief initialize and create the history of a second-order ordinary differential equation quadrature.
 *
 * zODE2InitHistory() initializes the history internally stored in a second-order ordinary differential
 * equation solver \a ode with the state \a x and \a v at the time \a t, supposing that the system was at
 * rest at the state before \a t. \a util is the same with that for zODE2Update().
 * For a first-order method, it calls zODEInitHistory() of the first-order ODE solver,
 * which degrades the order of accuracy of a multistep method only in the first k-1 steps, where k is the
 * number of steps of the method. See zODEInitHistory().
 * For "Leapfrog", it sets the velocity at a half step before \a t for \a v, which is accurate only in the
 * first order.
 *
 * zODE2CreateHistory() creates the history of \a ode with the state \a x and \a v at the time *\a t
 * with a time step \a dt.
 * For a first-order method, it calls zODECreateHistory() of the first-order ODE solver, which integrates \a x and \a v from *\a t by k-1 time steps. Namely, *\a t,
 * \a x and \a v are updated to those after k-1 steps. See zODECreateHistory().
 * For "Leapfrog", it computes the velocity at a half step before *\a t from the acceleration at *\a t,
 * which keeps the second-order accuracy. *\a t, \a x and \a v are not modified.
 *
 * They do nothing for "Symplectic", which has no history, and for first-order one-step methods.
 * \return
 * zODE2InitHistory() returns no value.
 *
 * zODE2CreateHistory() returns a pointer \a x, or the null pointer if \a dt is zero or it fails to
 * create a starter.
 * \sa
 * zODEInitHistory, zODECreateHistory
 */
#define zODE2InitHistory(ode,t,x,v,util)        do{ if( (ode)->com && (ode)->com->init_history ) (ode)->com->init_history( ode, t, x, v, util ); } while(0)
#define zODE2CreateHistory(ode,t,x,v,dt,util)   ( (dt) == 0 ? NULL : (ode)->com && (ode)->com->create_history ? (ode)->com->create_history( ode, t, x, v, dt, util ) : (x) )

/* regular update */
__ZM_EXPORT zVec _zODE2Cat(zVec y, double dt, zVec dy, zVec yn, void *ode);
__ZM_EXPORT zVec _zODE2Sub(zVec y1, zVec y2, zVec dy, void *ode);

#define zODE2AssignRegular(ode,type) do{ \
  zODEQueryAssign( &(ode)->_ode, #type ); \
  zODEAssignFunc( &(ode)->_ode, _zODE2Cat, _zODE2Sub ); \
} while(0)
__ZM_EXPORT const zODE2Com zm_ode2_regular_com; /* first-order methods (and obsolete "Regular") */

/* simplest symplectic update */
__ZM_EXPORT const zODE2Com zm_ode2_symplectic_com; /* "Symplectic" */

/* leapfrog update */
__ZM_EXPORT const zODE2Com zm_ode2_leapfrog_com; /* "Leapfrog" */

/* add the handle to the following list when you create a new method particular for second-order ODE. */
#define ZM_ODE2_COM_ARRAY \
  const zODE2Com *_zm_ode2_com[] = { \
    &zm_ode2_symplectic_com, &zm_ode2_leapfrog_com, \
    &zm_ode2_regular_com, \
    NULL, \
  }

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zODE2::zODE2(){ zODE2Init( this ); }
inline zODE2::zODE2(const char *str, int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec)) : zODE2(){
  if( dim < 1 ) throw std::invalid_argument( "zODE2: invalid size" );
  if( !zODE2QueryAssign( this, str ) ) throw std::invalid_argument( "zODE2: unknown method" );
  if( !zODE2Create( this, dim, num, f ) ) throw std::bad_alloc();
}
inline zODE2::~zODE2(){ zODE2Destroy( this ); }
inline zODE2 *zODE2::queryAssign(const char *str){
  zODE2Destroy( this );
  return zODE2QueryAssign( this, str );
}
inline void zODE2::assignFunc(zVec (* catf1)(zVec,double,zVec,zVec,void*), zVec (* catf2)(zVec,double,zVec,zVec,void*), zVec (* subf1)(zVec,zVec,zVec,void*), zVec (* subf2)(zVec,zVec,zVec,void*)){ zODE2AssignFunc( this, catf1, catf2, subf1, subf2 ); }
inline const char *zODE2::typestr() const { return com == &zm_ode2_regular_com ? _ode.typestr() : com ? com->typestr : NULL; }
inline zODE2 *zODE2::create(int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec)){
  zODE2Destroy( this );
  return zODE2Create( this, dim, num, f );
}
inline void zODE2::destroy(){ zODE2Destroy( this ); }
inline zVec zODE2::update(double t, zVec x, zVec v, double dt, void *util){ return zODE2Update( this, t, x, v, dt, util ); }
inline void zODE2::initHistory(double t, zVec x, zVec v, void *util){ zODE2InitHistory( this, t, x, v, util ); }
inline zVec zODE2::createHistory(double *t, zVec x, zVec v, double dt, void *util){ return zODE2CreateHistory( this, t, x, v, dt, util ); }
#endif /* __cplusplus */

#endif /* __ZM_ODE2_H__ */
