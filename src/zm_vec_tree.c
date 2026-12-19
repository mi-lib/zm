/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_tree - vector binary tree (kd-tree) class.
 */

#include <zm/zm_vec.h>

/* initialize a node of a vector tree as an empty node. */
static void _zVecTreeInitNode(zVecTree *node)
{
  node->split = -1; /* invalid split index */
  node->s[0] = node->s[1] = NULL;
  node->v = node->vmin = node->vmax = NULL;
}

/* initialize a vector tree. */
zVecTree *zVecTreeInit(zVecTree *tree, int dim)
{
  _zVecTreeInitNode( tree );
  tree->vmin = zVecAlloc( dim );
  tree->vmax = zVecAlloc( dim );
  if( !tree->vmin || !tree->vmax ){
    zVecTreeDestroy( tree );
    return NULL;
  }
  zVecSetAll( tree->vmin,-HUGE_VAL );
  zVecSetAll( tree->vmax, HUGE_VAL );
  return tree;
}

/* destroy a node of a vector tree except the node itself. */
static void _zVecTreeDestroyNode(zVecTree *node)
{
  int i;

  for( i=0; i<2; i++ )
    if( node->s[i] ){
      _zVecTreeDestroyNode( node->s[i] );
      free( node->s[i] );
    }
  zVecFree( node->v );
  zVecFree( node->vmin );
  zVecFree( node->vmax );
  _zVecTreeInitNode( node );
}

/* destroy a vector tree. */
void zVecTreeDestroy(zVecTree *tree)
{
  _zVecTreeDestroyNode( tree );
}

/* create a leaf of a vector tree, the bounding box of which is cut from that of the parent node. */
static zVecTree *_zVecTreeCreateLeaf(const zVecTree *node, int b, const zVec v)
{
  zVecTree *leaf;

  if( !( leaf = zAlloc( zVecTree, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  _zVecTreeInitNode( leaf );
  leaf->v = zVecClone( v );
  leaf->vmin = zVecClone( node->vmin );
  leaf->vmax = zVecClone( node->vmax );
  if( !leaf->v || !leaf->vmin || !leaf->vmax ){
    _zVecTreeDestroyNode( leaf );
    free( leaf );
    return NULL;
  }
  leaf->split = ( node->split + 1 ) % zVecSizeNC(v);
  if( b == 0 )
    zVecElemNC(leaf->vmin,node->split) = zVecElemNC(node->v,node->split);
  else /* b == 1 */
    zVecElemNC(leaf->vmax,node->split) = zVecElemNC(node->v,node->split);
  return leaf;
}

/* return an index of a node which contains a given vector. */
static int _zVecTreeChooseBranch(const zVecTree *node, const zVec v)
{
  return zVecElemNC(v,node->split) >= zVecElemNC(node->v,node->split) ? 0 : 1;
}

/* add a new vector to a tree. */
static zVecTree *_zVecTreeAdd(zVecTree *node, const zVec v)
{
  int b;

  if( node->s[( b = _zVecTreeChooseBranch( node, v ) )] )
    return _zVecTreeAdd( node->s[b], v );
  return ( node->s[b] = _zVecTreeCreateLeaf( node, b, v ) );
}

/* add a new vector to a tree. */
zVecTree *zVecTreeAdd(zVecTree *tree, const zVec v)
{
  if( !tree->vmin || !zVecSizeEqual( tree->vmin, v ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return NULL;
  }
  if( tree->split == -1 ){
    if( !( tree->v = zVecClone( v ) ) ) return NULL;
    tree->split = 0;
    return tree;
  }
  return _zVecTreeAdd( tree, v );
}

/* nearest neighbor search */

/* check if a sphere is overlapped with a bounding box of a node. */
static bool _zVecTreeIsOverlap(const zVecTree *node, const zVec c, double r)
{
  int i;
  double d, vd;

  for( d=0, i=0; i<zVecSizeNC(c); i++ ){
    vd = zVecElemNC(c,i);
    if( vd < zVecElemNC(node->vmin,i) )
      d += zSqr( vd - zVecElemNC(node->vmin,i) );
    if( vd > zVecElemNC(node->vmax,i) )
      d += zSqr( vd - zVecElemNC(node->vmax,i) );
  }
  return d <= r*r + zTOL ? true : false;
}

/* test if a node is the current nearest neighbor to a vector. */
static void _zVecTreeNNTest(const zVecTree *node, const zVec v, zVecTree **nn, double *dmin)
{
  double d;

  if( ( d = zVecDist( node->v, v ) ) < *dmin ){
    *nn = (zVecTree *)node;
    *dmin = d;
  }
}

/* an internal recursive call of the nearest neighbor search;
 * check the opposite side of branch.
 */
static double _zVecTreeNNOpp(const zVecTree *node, const zVec v, zVecTree **nn, double *dmin)
{
  _zVecTreeNNTest( node, v, nn, dmin );
  if( node->s[0] && _zVecTreeIsOverlap( node->s[0], v, *dmin ) )
    _zVecTreeNNOpp( node->s[0], v, nn, dmin );
  if( node->s[1] && _zVecTreeIsOverlap( node->s[1], v, *dmin ) )
    _zVecTreeNNOpp( node->s[1], v, nn, dmin );
  return *dmin;
}

/* an internal recursive call of the nearest neighbor search. */
static double _zVecTreeNN(const zVecTree *node, const zVec v, zVecTree **nn, double *dmin)
{
  int b;
  zVecTree *ob;

  if( node->s[( b = _zVecTreeChooseBranch( node, v ) )] )
    _zVecTreeNN( node->s[b], v, nn, dmin );
  _zVecTreeNNTest( node, v, nn, dmin );
  if( ( ob = node->s[1-b] ) && _zVecTreeIsOverlap( ob, v, *dmin ) )
    _zVecTreeNNOpp( ob, v, nn, dmin );
  return *dmin;
}

/* find the nearest neighbor to a vector in a tree. */
double zVecTreeNN(const zVecTree *tree, const zVec v, zVecTree **nn)
{
  double dmin = HUGE_VAL;

  *nn = NULL;
  if( tree->split == -1 ) return HUGE_VAL; /* empty tree */
  if( !zVecSizeEqual( tree->vmin, v ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return HUGE_VAL;
  }
  return _zVecTreeNN( tree, v, nn, &dmin );
}
