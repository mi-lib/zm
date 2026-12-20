/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_tree - vector binary tree (kd-tree) class.
 */

#ifndef __ZM_VEC_TREE_H__
#define __ZM_VEC_TREE_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVecTree
 * \brief binary tree of vectors (kd-tree).
 *
 * zVecTree is a node of a binary tree of vectors, the root of which represents the whole tree.
 *
 * In C++, zVecTree() initializes an empty tree, which has to be initialized by init() before vectors
 * are added. zVecTree(dim) initializes a tree for vectors of size \a dim, which throws
 * std::invalid_argument if \a dim is less than one, and std::bad_alloc if it fails to allocate memory.
 * The destructor destroys the tree. The copy constructor is not available, while the move
 * constructor is. init() destroys the tree in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zVecTree ){
  int split; /*!< split index */
  zVec v;    /*!< spliting vertex */
  zVec vmin; /*!< minimum corner of bounding box */
  zVec vmax; /*!< maximum corner of bounding box */
  zVecTree *s[2]; /*!< binary branches */
#ifdef __cplusplus
  zVecTree() : split{-1}, v{NULL}, vmin{NULL}, vmax{NULL}, s{NULL,NULL} {}
  explicit zVecTree(int dim);
  zVecTree(const zVecTree &) = delete;
  zVecTree(zVecTree &&src) noexcept;
  zVecTree &operator=(const zVecTree &) = delete;
  ~zVecTree();
  zVecTree *init(int dim);
  void destroy();
  zVecTree *add(const zVec _v);
  double nearestNeighbor(const zVec _v, zVecTree **nn) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize and destroy a tree of vectors.
 *
 * zVecTreeInit() initializes a tree of vectors \a tree for vectors of size \a dim.
 *
 * zVecTreeDestroy() destroys \a tree. It is safe to destroy a tree that failed to be initialized
 * or has already been destroyed.
 * \return
 * zVecTreeInit() returns a pointer \a tree if it succeeds. Otherwise, the null pointer is returned.
 *
 * zVecTreeDestroy() returns no value.
 */
__ZM_EXPORT zVecTree *zVecTreeInit(zVecTree *tree, int dim);
__ZM_EXPORT void zVecTreeDestroy(zVecTree *tree);

/*! \brief add a vector to a tree of vectors.
 *
 * zVecTreeAdd() adds a copy of a vector \a v to a tree of vectors \a tree.
 * \return
 * zVecTreeAdd() returns a pointer to the node that holds the copy of \a v. If the size of \a v
 * does not match that of \a tree or it fails to allocate memory, the null pointer is returned.
 */
__ZM_EXPORT zVecTree *zVecTreeAdd(zVecTree *tree, const zVec v);

/*! \brief nearest neighbor of a vector in a tree of vectors.
 *
 * zVecTreeNN() finds the nearest neighbor to a vector \a v in a tree of vectors \a tree. A
 * pointer to the node of the nearest neighbor is stored where \a nn points.
 * \return
 * zVecTreeNN() returns the distance between \a v and the nearest neighbor. If \a tree is empty or
 * the size of \a v does not match that of \a tree, HUGE_VAL is returned, and the null pointer is
 * stored where \a nn points.
 */
__ZM_EXPORT double zVecTreeNN(const zVecTree *tree, const zVec v, zVecTree **nn);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVecTree::zVecTree(int dim) : zVecTree(){
  if( dim < 1 ) throw std::invalid_argument( "zVecTree: invalid dimension" );
  if( !zVecTreeInit( this, dim ) ) throw std::bad_alloc();
}
inline zVecTree::zVecTree(zVecTree &&src) noexcept : split{src.split}, v{src.v}, vmin{src.vmin}, vmax{src.vmax}, s{src.s[0],src.s[1]} {
  src.split = -1;
  src.v = src.vmin = src.vmax = NULL;
  src.s[0] = src.s[1] = NULL;
}
inline zVecTree::~zVecTree(){ zVecTreeDestroy( this ); }
inline zVecTree *zVecTree::init(int dim){
  zVecTreeDestroy( this );
  return zVecTreeInit( this, dim );
}
inline void zVecTree::destroy(){ zVecTreeDestroy( this ); }
inline zVecTree *zVecTree::add(const zVec _v){ return zVecTreeAdd( this, _v ); }
inline double zVecTree::nearestNeighbor(const zVec _v, zVecTree **nn) const { return zVecTreeNN( this, _v, nn ); }
#endif /* __cplusplus */

#endif /* __ZM_VEC_TREE_H__ */
