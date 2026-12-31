/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_direct - optimization tools: DIRECT method.
 */
#include <zm/zm_opt.h>

/* maximum level of division, at which the width of a region relative to the range is close to the
 * resolution of double-precision floating-point values. */
#define ZOPT_DIRECT_LEVEL_MAX 32

/* ratio of the number of regions at termination to that when the best region reaches the maximum level.
 * The search is continued until the number of regions reaches it in order to find better solutions. */
#define ZOPT_DIRECT_CONTINUATION_RATIO 3

/* hyper-rectangle region */
typedef struct{
  zVec x;
  double val;
  int *level;
  uint order; /* order of insertion to a set to be referred to when values are equal */
} zOptDIRECTRect;

/* free memory for a hyper-rectangle region */
static zOptDIRECTRect *_zOptDIRECTRectFree(zOptDIRECTRect *rect)
{
  zVecFree( rect->x );
  free( rect->level );
  free( rect );
  return NULL;
}

/* allocate memory for a hyper-rectangle region */
static zOptDIRECTRect *_zOptDIRECTRectAlloc(int dim)
{
  zOptDIRECTRect *rect;

  if( !( rect = zAlloc( zOptDIRECTRect, 1 ) ) ) return NULL;
  rect->x = zVecAlloc( dim );
  rect->level = zAlloc( int, dim );
  if( !rect->x || !rect->level ) return _zOptDIRECTRectFree( rect );
  return rect;
}

/* clone a hyper-rectangle region */
static zOptDIRECTRect *_zOptDIRECTRectClone(zOptDIRECTRect *src)
{
  zOptDIRECTRect *dest;

  if( !( dest = _zOptDIRECTRectAlloc( zVecSizeNC(src->x) ) ) ) return NULL;
  zVecCopyNC( src->x, dest->x );
  dest->val = src->val;
  memcpy( dest->level, src->level, sizeof(int)*zVecSizeNC(src->x) );
  return dest;
}

/* evaluate the center value of a hyper-rectangle region */
static double _zOptDIRECTRectEval(zOptDIRECTRect *rect, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, zVec v)
{
  rect->val = f( zVecScale( rect->x, min, max, v ), util );
  if( zIsNan( rect->val ) ) rect->val = HUGE_VAL; /* NaN is not comparable. */
  return rect->val;
}

#ifdef DEBUG
/* print out properties of a hyper-rectangle region */
static void _zOptDIRECTRectFPrint(FILE *fp, zOptDIRECTRect *rect)
{
  int i;

  fprintf( fp, "center: " );
  zVecFPrint( fp, rect->x );
  fprintf( fp, "val = %.10g\n", rect->val );
  fprintf( fp, "level:" );
  for( i=0; i<zVecSizeNC(rect->x); i++ )
    fprintf( fp, " %d", rect->level[i] );
  fprintf( fp, "\n" );
}
#endif

/* heap of hyper-rectangle regions */
ZEDA_DEF_HEAP_CLASS( , zOptDIRECTRectHeap, zOptDIRECTRect* )

/* free memory for a hyper-rectangle region in a heap */
static void _zOptDIRECTRectHeapDataFree(zOptDIRECTRect **rect){ _zOptDIRECTRectFree( *rect ); }

ZEDA_DEF_HEAP_CLASS_METHOD( zOptDIRECTRectHeap, zOptDIRECTRect*, NULL, _zOptDIRECTRectHeapDataFree )

/* the hyper-rectangle region with the minimum value in a heap */
#define _zOptDIRECTRectHeapMin(heap) ( (heap)->child[0]->data )

/* compare two hyper-rectangle regions in a heap */
static int _zOptDIRECTRectHeapCmp(zOptDIRECTRectHeap *node1, zOptDIRECTRectHeap *node2, void *dummy)
{
  if( node1->data->val < node2->data->val ) return 1;
  if( node1->data->val > node2->data->val ) return 0;
  return node1->data->order < node2->data->order ? 1 : 0;
}

/* insert a hyper-rectangle region into a heap */
static bool _zOptDIRECTRectHeapInsert(zOptDIRECTRectHeap *heap, zOptDIRECTRect *rect)
{
  return zTreeAddHeap( zOptDIRECTRectHeap, heap, &rect, _zOptDIRECTRectHeapCmp, NULL ) ? true : false;
}

/* pick up the hyper-rectangle region with the minimum value and delete it from a heap */
static zOptDIRECTRect *_zOptDIRECTRectHeapDeleteMin(zOptDIRECTRectHeap *heap)
{
  zOptDIRECTRectHeap *node;
  zOptDIRECTRect *rect;

  node = zTreeGetHeap( zOptDIRECTRectHeap, heap, _zOptDIRECTRectHeapCmp, NULL );
  rect = node->data;
  free( node );
  return rect;
}

#ifdef DEBUG
/* print out hyper-rectangle regions in a heap */
static void _zOptDIRECTRectHeapFPrint(FILE *fp, zOptDIRECTRectHeap *node)
{
  if( !node ) return;
  _zOptDIRECTRectFPrint( fp, node->data );
  _zOptDIRECTRectHeapFPrint( fp, node->child[0] );
  _zOptDIRECTRectHeapFPrint( fp, node->child[1] );
}

/* print out the centers of hyper-rectangle regions in a heap */
static void _zOptDIRECTRectHeapCenterFPrint(FILE *fp, zOptDIRECTRectHeap *node)
{
  int i;

  if( !node ) return;
  for( i=0; i<zVecSizeNC(node->data->x); i++ )
    fprintf( fp, "%.10g ", zVecElemNC(node->data->x,i) );
  fprintf( fp, "%.10g\n", node->data->val );
  _zOptDIRECTRectHeapCenterFPrint( fp, node->child[0] );
  _zOptDIRECTRectHeapCenterFPrint( fp, node->child[1] );
}
#endif

/* a set of hyper-rectangle regions grouped based on levels */
typedef struct{
  int level_max;
  zOptDIRECTRectHeap *heap;
  uint count; /* number of insertions */
  double min_val;
  int min_level;
  double conv_val; /* minimum value when the best region reached the maximum level */
  uint conv_num;   /* number of regions at that time */
} zOptDIRECTRectSet;

/* allocate a set of hyper-rectangle regions */
static zOptDIRECTRectSet *_zOptDIRECTRectSetAlloc(zOptDIRECTRectSet *set, int level_max)
{
  int i;

  if( !( set->heap = zAlloc( zOptDIRECTRectHeap, level_max+1 ) ) ) return NULL;
  for( i=0; i<=level_max; i++ )
    zTreeInit( zOptDIRECTRectHeap, &set->heap[i] );
  set->count = 0;
  set->level_max = level_max;
  set->min_level = 0;
  set->conv_val = HUGE_VAL;
  set->conv_num = 0;
  return set;
}

/* destroy a set of hyper-rectangle regions */
static void _zOptDIRECTRectSetDestroy(zOptDIRECTRectSet *set)
{
  int i;

  for( i=0; i<=set->level_max; i++ )
    zTreeDestroy( zOptDIRECTRectHeap, &set->heap[i] );
  zFree( set->heap );
  set->level_max = 0;
}

/* insert a hyper-rectangle region at a level to a set */
static bool _zOptDIRECTRectSetInsert(zOptDIRECTRectSet *set, int level, zOptDIRECTRect *rect)
{
  rect->order = set->count++;
  return _zOptDIRECTRectHeapInsert( &set->heap[level], rect );
}

/* initialize a set of hyper-rectangle regions */
static zOptDIRECTRectSet *_zOptDIRECTRectSetInit(zOptDIRECTRectSet *set, double (* f)(const zVec,void*), void *util, int dim, const zVec min, const zVec max, zVec x)
{
  zOptDIRECTRect *rect;

  if( !( rect = _zOptDIRECTRectAlloc( dim ) ) ) return NULL;
  zVecSetAll( rect->x, 0.5 );
  _zOptDIRECTRectEval( rect, f, util, min, max, x );
  memset( rect->level, 0, sizeof(int)*dim );
  if( !_zOptDIRECTRectSetInsert( set, 0, rect ) ){
    _zOptDIRECTRectFree( rect );
    return NULL;
  }
  return set;
}

/* find the minimum value in a set of hyper-rectangle regions. The smallest region is chosen from those
 * with an equal value, since values around the solution are often equal due to rounding errors. As long as
 * no finite value is found, the largest one is chosen in order to look over the whole range. */
static bool _zOptDIRECTRectSetFindMin(zOptDIRECTRectSet *set)
{
  double val;
  int i;

  set->min_val = HUGE_VAL;
  set->min_level = -1;
  for( i=0; i<=set->level_max; i++ ){
    if( zTreeIsEmpty( &set->heap[i] ) ) continue;
    val = _zOptDIRECTRectHeapMin( &set->heap[i] )->val;
    if( set->min_level < 0 || val < set->min_val || ( val == set->min_val && val < HUGE_VAL ) ){
      set->min_val = val;
      set->min_level = i;
    }
  }
  if( set->min_level < 0 ){
    ZRUNERROR( ZM_ERR_FATAL );
    return false;
  }
  return true;
}

/* check if the search in a set of hyper-rectangle regions is converged */
static bool _zOptDIRECTRectSetIsConverged(zOptDIRECTRectSet *set)
{
  uint num = 0;
  int i;

  if( set->min_level < set->level_max ) return false;
  for( i=0; i<set->level_max; i++ )
    num += set->heap[i].size;
  if( num == 0 ) return true; /* no more regions to be divided */
  num += set->heap[set->level_max].size;
  if( set->min_val < set->conv_val ){
    set->conv_val = set->min_val;
    set->conv_num = num;
  }
  return num >= ZOPT_DIRECT_CONTINUATION_RATIO * set->conv_num;
}

/* a dividing pattern of a hyper-rectangle region */
typedef struct{
  bool is_active;
  zOptDIRECTRect *rect_pos;
  zOptDIRECTRect *rect_neg;
  double w;
} zOptDIRECTRectPattern;

/* allocate a dividing pattern of a hyper-rectangle region */
static zOptDIRECTRectPattern *_zOptDIRECTRectPatternAlloc(int dim)
{
  zOptDIRECTRectPattern *pat;
  int i;

  if( !( pat = zAlloc( zOptDIRECTRectPattern, dim ) ) ) return NULL;
  for( i=0; i<dim; i++ ){
    pat[i].is_active = false;
    pat[i].rect_pos = pat[i].rect_neg = NULL;
    pat[i].w = HUGE_VAL;
  }
  return pat;
}

/* destroy a dividing pattern of a hyper-rectangle region */
static void _zOptDIRECTRectPatternDestroy(zOptDIRECTRectPattern *pat, int dim)
{
  int i;

  for( i=0; i<dim; i++ ){
    pat[i].is_active = false;
    if( pat[i].rect_pos ) _zOptDIRECTRectFree( pat[i].rect_pos );
    if( pat[i].rect_neg ) _zOptDIRECTRectFree( pat[i].rect_neg );
  }
  free( pat );
}

/* create a dividing pattern of a hyper-rectangle region */
static bool _zOptDIRECTRectPatternCreate(zOptDIRECTRectPattern *pat, int i, int level, zOptDIRECTRect *rect, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, zVec x)
{
  double d;

  pat->is_active = true;
  pat->rect_pos = _zOptDIRECTRectClone( rect );
  pat->rect_neg = _zOptDIRECTRectClone( rect );
  if( !pat->rect_pos || !pat->rect_neg ) return false; /* to be freed by _zOptDIRECTRectPatternDestroy() */
  d = pow( 3.0, -(level+1) );
  zVecElemNC(pat->rect_pos->x,i) += d;
  _zOptDIRECTRectEval( pat->rect_pos, f, util, min, max, x );
  zVecElemNC(pat->rect_neg->x,i) -= d;
  _zOptDIRECTRectEval( pat->rect_neg, f, util, min, max, x );
  pat->w = zMin( pat->rect_pos->val, pat->rect_neg->val );
  return true;
}

/* divide a hyper-rectangle region, and put it back to a set */
static bool _zOptDIRECTRectSetRectDivide(zOptDIRECTRectSet *set, int level, zOptDIRECTRect *rect, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, zVec x)
{
  zOptDIRECTRectPattern *pat;
  zIntList index;
  zIntListCell *cp, *ncp;
  bool ret = true;
  int i;

  zListInit( &index );
  if( !( pat = _zOptDIRECTRectPatternAlloc( zVecSizeNC(rect->x) ) ) ){
    _zOptDIRECTRectFree( rect );
    return false;
  }
  for( i=0; i<zVecSizeNC(rect->x); i++ ){
    if( rect->level[i] != level ) continue;
    /* find directions of longest edges */
    if( !_zOptDIRECTRectPatternCreate( &pat[i], i, level, rect, f, util, min, max, x ) ){
      ret = false;
      goto TERMINATE;
    }
    zListForEach( &index, cp )
      if( pat[cp->data].w > pat[i].w ) break;
    if( !( ncp = zAlloc( zIntListCell, 1 ) ) ){
      ret = false;
      goto TERMINATE;
    }
    ncp->data = i;
    zListInsertPrev( &index, cp, ncp );
  }
  /* divide the region in directions of longest edges */
  zListForEach( &index, cp ){
    rect->level[cp->data] = level + 1;
    memcpy( pat[cp->data].rect_pos->level, rect->level, sizeof(int)*zVecSizeNC(rect->x) );
    memcpy( pat[cp->data].rect_neg->level, rect->level, sizeof(int)*zVecSizeNC(rect->x) );
    if( cp == zListHead(&index) ) level++;
    if( !_zOptDIRECTRectSetInsert( set, level, pat[cp->data].rect_pos ) ){
      ret = false;
      goto TERMINATE;
    }
    pat[cp->data].rect_pos = NULL;
    if( !_zOptDIRECTRectSetInsert( set, level, pat[cp->data].rect_neg ) ){
      ret = false;
      goto TERMINATE;
    }
    pat[cp->data].rect_neg = NULL;
  }
 TERMINATE:
  zListDestroy( zIntListCell, &index );
  _zOptDIRECTRectPatternDestroy( pat, zVecSizeNC(rect->x) );
  if( !_zOptDIRECTRectSetInsert( set, level, rect ) ){
    _zOptDIRECTRectFree( rect );
    ret = false;
  }
  return ret;
}

#ifdef DEBUG
/* print out a set of hyper-rectangle regions */
static void _zOptDIRECTRectSetFPrint(FILE *fp, zOptDIRECTRectSet *set)
{
  int i = 0;

  fprintf( fp, "*** rectangle set ***\n" );
  for( i=0; i<=set->level_max; i++ ){
    fprintf( fp, "[level=%d]\n", i );
    _zOptDIRECTRectHeapFPrint( fp, set->heap[i].child[0] );
  }
}

/* print out centers of hyper-rectangle regions in a set */
static void _zOptDIRECTRectSetCenterFPrint(FILE *fp, zOptDIRECTRectSet *set)
{
  int i;

  for( i=0; i<=set->level_max; i++ )
    _zOptDIRECTRectHeapCenterFPrint( fp, set->heap[i].child[0] );
}
#endif

/* a set of potentially optimal hyper-rectangle regions */
typedef struct{
  int level_max;
  zOptDIRECTRect **rect;
} zOptDIRECTRectPOR;

/* allocate memory for a set of potentially optimal hyper-rectangle regions */
static zOptDIRECTRectPOR *_zOptDIRECTRectPORAlloc(zOptDIRECTRectPOR *por, int level_max)
{
  int i;

  if( !( por->rect = zAlloc( zOptDIRECTRect*, level_max+1 ) ) ) return NULL;
  por->level_max = level_max;
  for( i=0; i<=level_max; i++ )
    por->rect[i] = NULL;
  return por;
}

/* free memory of a set of potentially optimal hyper-rectangle regions */
static void _zOptDIRECTRectPORFree(zOptDIRECTRectPOR *por)
{
  int i;

  for( i=0; i<=por->level_max; i++ ) /* regions left undivided in case of an error */
    if( por->rect[i] ) _zOptDIRECTRectFree( por->rect[i] );
  zFree( por->rect );
  por->level_max = 0;
}

/* identify potentially optimal hyper-rectangle regions */
static void _zOptDIRECTRectPORIdent(zOptDIRECTRectPOR *por, zOptDIRECTRectSet *set)
{
  zOptDIRECTRect *rect;
  double gmax, g;
  int i = 0, j, k;

  while( zTreeIsEmpty( &set->heap[i] ) ) i++;
  while( i < set->level_max ){ /* regions at the maximum level are not divided. */
    rect = por->rect[i] = _zOptDIRECTRectHeapDeleteMin( &set->heap[i] );
    if( i == set->min_level ) break;
    gmax = 0;
    j = set->min_level;
    for( k=i+1; k<=set->min_level; k++ ){
      if( zTreeIsEmpty( &set->heap[k] ) ) continue;
      g = pow(3.0,i) * ( rect->val - _zOptDIRECTRectHeapMin(&set->heap[k])->val ) / ( 1 - pow(3.0,i-k) );
      if( g >= gmax ){
        gmax = g;
        j = k;
      }
    }
    i = j;
  }
}

/* divide potentially optimal hyper-rectangle regions */
static bool _zOptDIRECTRectPORSetDivide(zOptDIRECTRectPOR *por, zOptDIRECTRectSet *set, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, zVec x)
{
  zOptDIRECTRect *rect;
  int i;

  for( i=0; i<por->level_max; i++ ){
    if( !( rect = por->rect[i] ) ) continue;
    por->rect[i] = NULL;
    if( !_zOptDIRECTRectSetRectDivide( set, i, rect, f, util, min, max, x ) ) return false;
  }
  return true;
}

#ifdef DEBUG
/* print out a set of potentially optimal hyper-rectangle regions */
static void _zOptDIRECTRectPORFPrint(FILE *fp, zOptDIRECTRectPOR *por)
{
  int i;

  fprintf( fp, "*** potentially optimal rectangle set ***\n" );
  for( i=0; i<=por->level_max; i++ ){
    fprintf( fp, "[level=%d]\n", i );
    if( por->rect[i] )
      _zOptDIRECTRectFPrint( fp, por->rect[i] );
  }
}
#endif

/* level of division at which the width of a region relative to the range is not greater than a tolerance */
static int _zOptDIRECTLevelMax(double tol)
{
  if( tol >= 1 ) return 0;
  return tol > pow( 3.0, -ZOPT_DIRECT_LEVEL_MAX ) ? (int)ceil( -zLog( 3, tol ) ) : ZOPT_DIRECT_LEVEL_MAX;
}

/* solve an optimization problem by DIRECT method. */
int zOptSolveDIRECT(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval)
{
  zOptDIRECTRectSet set;
  zOptDIRECTRectPOR por;
  zOptDIRECTRect *best;
  int level_max;
  int i, ret = -1;

  if( !zVecSizeEqual( min, ans ) || !zVecSizeEqual( max, ans ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  level_max = _zOptDIRECTLevelMax( tol );
  if( !_zOptDIRECTRectSetAlloc( &set, level_max ) ){
    ZALLOCERROR();
    return -1;
  }
  if( !_zOptDIRECTRectPORAlloc( &por, level_max ) ){
    ZALLOCERROR();
    goto TERMINATE2;
  }
  if( !_zOptDIRECTRectSetInit( &set, f, util, zVecSizeNC(ans), min, max, ans ) ){
    ZALLOCERROR();
    goto TERMINATE1;
  }
  if( iter <= 0 ) iter = ZOPT_DIRECT_MAX_ITER_NUM;
  for( i=0; i<iter; i++ ){
    if( !_zOptDIRECTRectSetFindMin( &set ) ) goto TERMINATE1;
    if( _zOptDIRECTRectSetIsConverged( &set ) ){
      ret = i;
      break;
    }
    _zOptDIRECTRectPORIdent( &por, &set );
    if( !_zOptDIRECTRectPORSetDivide( &por, &set, f, util, min, max, ans ) ){
      ZALLOCERROR();
      goto TERMINATE1;
    }
  }
  if( ret < 0 ){ /* regions have been divided since the last search for the minimum. */
    if( !_zOptDIRECTRectSetFindMin( &set ) ) goto TERMINATE1;
    if( set.min_level == set.level_max )
      ret = iter;
    else
      ZM_ITER_WARN( iter );
  }
  best = _zOptDIRECTRectHeapMin( &set.heap[set.min_level] );
  zVecScale( best->x, min, max, ans );
  if( eval ) *eval = best->val;
 TERMINATE1:
  _zOptDIRECTRectPORFree( &por );
 TERMINATE2:
  _zOptDIRECTRectSetDestroy( &set );
  return ret;
}
