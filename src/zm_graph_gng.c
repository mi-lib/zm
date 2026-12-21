/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_graph_gng: Growing Neural Gas.
 */

#include <zm/zm_graph_gng.h>

/* destructor of unit data */
static void _zGNGUnitDestroy(zGraphNode *unit)
{
  zVecFree( ((zGNGUnit *)unit)->data.v );
}

static zGNGUnit *_zGNGAddUnit(zGNG *gng, zVec v)
{
  zGNGUnit *unit;

  if( !( unit = zGraphAddNode( &gng->graph, zGNGUnit ) ) ) return NULL;
  if( !( unit->data.v = zVecClone( v ) ) ){
    zGraphDeleteNode( &gng->graph, unit );
    return NULL;
  }
  unit->data.error = 0;
  return unit;
}

static bool _zGNGConnect(zGNG *gng, zGNGUnit *unit1, zGNGUnit *unit2)
{
  zGNGEdge *edge;

  if( !( edge = zGraphConnect( &gng->graph, zGNGEdge, unit1, unit2 ) ) ) return false;
  edge->data.age = 0;
  return true;
}

/* delete an edge, and the end units if they become isolated. */
static void _zGNGDeleteEdge(zGNG *gng, zGNGEdge *edge)
{
  zGNGUnit *unit1, *unit2;

  unit1 = zGraphEdgeTail( edge, zGNGUnit );
  unit2 = zGraphEdgeHead( edge, zGNGUnit );
  zGraphDeleteEdge( &gng->graph, edge );
  if( zGraphNodeDegree( unit1 ) == 0 ) zGraphDeleteNode( &gng->graph, unit1 );
  if( zGraphNodeDegree( unit2 ) == 0 ) zGraphDeleteNode( &gng->graph, unit2 );
}

/* default sampler, which randomly selects a vector of a set of vectors given as zVecData. */
static zVec _zGNGDefaultSampler(zVec v, void *util)
{
  zVec sample;

  return ( sample = zVecDataSelectRand( (zVecData *)util ) ) ? zVecCopy( sample, v ) : NULL;
}

/* check if a set of vectors has two different vectors. */
static bool _zGNGDataHasTwoSamples(zVecData *data)
{
  zVecData view;
  zVec v1, v;

  zVecDataAssignData( &view, data ); /* not to move the cursor of data */
  zVecDataRewind( &view );
  if( ( v1 = zVecDataFetch( &view ) ) )
    while( ( v = zVecDataFetch( &view ) ) )
      if( !zVecEqual( v, v1, zTOL ) ) return true;
  return false;
}

/* initialize Growing Neural Gas with the reason of a failure. */
zGNGInitResult _zGNGInit(zGNG *gng, int dim, zVec (* f)(zVec,void*), void *util)
{
  zGNGUnit *unit1, *unit2;
  zGNGInitResult ret = ZM_GNG_INIT_ALLOC_ERROR;
  int i;

  zGraphInit( &gng->graph, false, _zGNGUnitDestroy, NULL );
  zGNGSetBatchTrialSize( gng, ZM_GNG_DEFAULT_BATCH_TRIAL_SIZE );
  zGNGSetLifetime( gng, ZM_GNG_DEFAULT_LIFETIME );
  zGNGSetExtentionCoeffClosest( gng, ZM_GNG_DEFAULT_EXTENTION_COEFF_CLOSEST );
  zGNGSetExtentionCoeffNeighbor( gng, ZM_GNG_DEFAULT_EXTENTION_COEFF_NEIGHBOR );
  zGNGSetErrorReductionRatio1( gng, ZM_GNG_DEFAULT_REDUCTION_RATIO1 );
  zGNGSetErrorReductionRatio2( gng, ZM_GNG_DEFAULT_REDUCTION_RATIO2 );
  zGNGSetSampler( gng, f ? f : _zGNGDefaultSampler );
  if( !( gng->_v = zVecAlloc( dim ) ) ){
    ZALLOCERROR();
    goto ZM_GNG_INIT_FAIL;
  }
  /* first two units */
  if( !f && !_zGNGDataHasTwoSamples( (zVecData *)util ) ) goto ZM_GNG_INIT_SAMPLE_FAIL;
  if( !gng->sampler( gng->_v, util ) ) goto ZM_GNG_INIT_SAMPLE_FAIL;
  if( !( unit1 = _zGNGAddUnit( gng, gng->_v ) ) ) goto ZM_GNG_INIT_FAIL;
  /* A sampler is regarded as failing if it does not generate a different sample in ZM_GNG_INIT_MAX_TRIAL
     trials. If a different sample is generated with the probability of 1/2 or more at each trial, the
     probability of wrong judgement is 2^-20 < 1e-6. The default sampler does not need this limit, since
     the set of vectors is checked to have two different vectors in advance. */
  for( i=0; ; i++ ){
    if( f && i >= ZM_GNG_INIT_MAX_TRIAL ) goto ZM_GNG_INIT_SAMPLE_FAIL;
    if( !gng->sampler( gng->_v, util ) ) goto ZM_GNG_INIT_SAMPLE_FAIL;
    if( !zVecEqual( gng->_v, unit1->data.v, zTOL ) ) break;
  }
  if( !( unit2 = _zGNGAddUnit( gng, gng->_v ) ) ) goto ZM_GNG_INIT_FAIL;
  if( !_zGNGConnect( gng, unit1, unit2 ) ) goto ZM_GNG_INIT_FAIL;
  return ZM_GNG_INIT_SUCCESS;

 ZM_GNG_INIT_SAMPLE_FAIL:
  ZRUNERROR( ZM_ERR_GNG_SAMPLE );
  ret = ZM_GNG_INIT_SAMPLE_ERROR;
 ZM_GNG_INIT_FAIL:
  zGNGDestroy( gng );
  return ret;
}

/* initialize Growing Neural Gas. */
zGNG *zGNGInit(zGNG *gng, int dim, zVec (* f)(zVec,void*), void *util)
{
  return _zGNGInit( gng, dim, f, util ) == ZM_GNG_INIT_SUCCESS ? gng : NULL;
}

/* destroy Growing Neural Gas. */
void zGNGDestroy(zGNG *gng)
{
  zGraphDestroy( &gng->graph );
  zVecFree( gng->_v );
  gng->_v = NULL;
}

static void _zGNGFindProximity2(zGNG *gng, zVec v, zGNGUnit **unit1, zGNGUnit **unit2)
{
  zGNGUnit *uc;
  double d, dmin1 = HUGE_VAL, dmin2 = HUGE_VAL;

  *unit1 = *unit2 = NULL;
  zGraphForEachNode( &gng->graph, zGNGUnit, uc ){
    d = zVecSqrDist( v, uc->data.v );
    if( d < dmin1 ){
      *unit2 = *unit1;
      dmin2 = dmin1;
      *unit1 = uc;
      dmin1 = d;
    } else
    if( d < dmin2 ){
      *unit2 = uc;
      dmin2 = d;
    }
  }
}

static zGNGUnit *_zGNGFindPivot(zGNG *gng)
{
  zGNGUnit *uc, *pivot;

  pivot = NULL;
  zGraphForEachNode( &gng->graph, zGNGUnit, uc ){
    if( !pivot || uc->data.error >= pivot->data.error ) pivot = uc;
  }
  return pivot;
}

static zGNGUnit *_zGNGFindSeed(zGNGUnit *pivot)
{
  zGNGUnit *uc, *seed;
  zGraphHalf *half;

  seed = NULL;
  zGraphNodeForEachOut( pivot, half ){
    uc = zGraphOutNeighbor( half, zGNGUnit );
    if( !seed || uc->data.error >= seed->data.error ) seed = uc;
  }
  zGraphNodeForEachIn( pivot, half ){
    uc = zGraphInNeighbor( half, zGNGUnit );
    if( !seed || uc->data.error >= seed->data.error ) seed = uc;
  }
  return seed;
}

/* move a neighbor of the closest unit toward the input, and age the edge between them. */
static bool _zGNGAdaptNeighbor(zGNG *gng, zGNGUnit *un, zGNGEdge *edge, zGNGUnit *u2)
{
  zVecInterDivDRC( un->data.v, gng->_v, gng->extention_coeff_neighbor );
  if( un == u2 ){
    edge->data.age = 0;
    return true;
  }
  edge->data.age++;
  return false;
}

/* remove edges of the closest unit older than the lifetime, and units which become isolated. */
static void _zGNGRemoveAgedEdge(zGNG *gng, zGNGUnit *u1)
{
  zGraphHalf *half, *next;
  zGNGEdge *edge;

  for( half=zListCellNext(zListRoot(&zGraphNodeBase(u1)->out)); half!=zListRoot(&zGraphNodeBase(u1)->out); half=next ){
    next = zListCellNext(half);
    if( ( edge = zGraphOutEdge( half, zGNGEdge ) )->data.age > gng->lifetime ) _zGNGDeleteEdge( gng, edge );
  }
  for( half=zListCellNext(zListRoot(&zGraphNodeBase(u1)->in)); half!=zListRoot(&zGraphNodeBase(u1)->in); half=next ){
    next = zListCellNext(half);
    if( ( edge = zGraphInEdge( half, zGNGEdge ) )->data.age > gng->lifetime ) _zGNGDeleteEdge( gng, edge );
  }
}

static bool _zGNGAdapt(zGNG *gng, void *util)
{
  zGNGUnit *u1, *u2;
  zGraphHalf *half;
  bool u2_is_neighbor = false;

  if( !gng->sampler( gng->_v, util ) ) return false;
  _zGNGFindProximity2( gng, gng->_v, &u1, &u2 );
  u1->data.error += zVecSqrDist( u1->data.v, gng->_v );
  zVecInterDivDRC( u1->data.v, gng->_v, gng->extention_coeff_closest );
  zGraphNodeForEachOut( u1, half )
    if( _zGNGAdaptNeighbor( gng, zGraphOutNeighbor( half, zGNGUnit ), zGraphOutEdge( half, zGNGEdge ), u2 ) )
      u2_is_neighbor = true;
  zGraphNodeForEachIn( u1, half )
    if( _zGNGAdaptNeighbor( gng, zGraphInNeighbor( half, zGNGUnit ), zGraphInEdge( half, zGNGEdge ), u2 ) )
      u2_is_neighbor = true;
  /* connect the closest and the second closest units before removing aged edges
     so that the closest unit does not become isolated. */
  if( !u2_is_neighbor && !_zGNGConnect( gng, u1, u2 ) ) return false;
  _zGNGRemoveAgedEdge( gng, u1 );
  return true;
}

static bool _zGNGGrow(zGNG *gng)
{
  zGNGUnit *ur, *u1, *u2;

  u1 = _zGNGFindPivot( gng );
  u2 = _zGNGFindSeed( u1 );
  zVecMid( u1->data.v, u2->data.v, gng->_v );
  if( !( ur = _zGNGAddUnit( gng, gng->_v ) ) ) return false;
  u1->data.error *= gng->error_reduction_ratio1;
  u2->data.error *= gng->error_reduction_ratio1;
  ur->data.error = u1->data.error;
  if( !_zGNGConnect( gng, u1, ur ) || !_zGNGConnect( gng, u2, ur ) ){
    if( zGraphNodeDegree( ur ) == 0 ) zGraphDeleteNode( &gng->graph, ur );
    return false;
  }
  _zGNGDeleteEdge( gng, zGraphFindEdge( &gng->graph, zGNGEdge, u1, u2 ) );
  return true;
}

/* decrease errors of all units. */
static void _zGNGReduceError(zGNG *gng)
{
  zGNGUnit *unit;

  zGraphForEachNode( &gng->graph, zGNGUnit, unit )
    unit->data.error *= gng->error_reduction_ratio2;
}

/* update Growing Neural Gas. */
bool zGNGUpdate(zGNG *gng, void *util)
{
  int i;
  bool ret = true;

  for( i=0; i<gng->batch_trial_size; i++ ){
    if( !_zGNGAdapt( gng, util ) ) ret = false;
    if( i < gng->batch_trial_size - 1 ) _zGNGReduceError( gng );
  }
  if( !_zGNGGrow( gng ) ) ret = false;
  _zGNGReduceError( gng );
  return ret;
}

/* print out units and edges of Growing Neural Gas (for debug). */
void zGNGFPrint(FILE *fp, const zGNG *gng)
{
  zGNGUnit *unit;
  zGNGEdge *edge;

  fprintf( fp, "number of units = %d\n", zGNGUnitNum(gng) );
  zGraphForEachNode( &gng->graph, zGNGUnit, unit ){
    fprintf( fp, "(unit) %p: error = %g, degree = %d, vec:", (void *)unit, unit->data.error, zGraphNodeDegree(unit) );
    zVecFPrint( fp, unit->data.v );
  }
  fprintf( fp, "number of edges = %d\n", zGNGEdgeNum(gng) );
  zGraphForEachEdge( &gng->graph, zGNGEdge, edge )
    fprintf( fp, "(edge) %p - %p: age = %d\n", (void *)zGraphEdgeTail(edge,zGNGUnit), (void *)zGraphEdgeHead(edge,zGNGUnit), edge->data.age );
}

/* output edges of Growing Neural Gas. */
void zGNGFWrite(FILE *fp, const zGNG *gng)
{
  zGNGEdge *edge;

  zGraphForEachEdge( &gng->graph, zGNGEdge, edge ){
    zVecValueNLFPrint( fp, zGraphEdgeTail( edge, zGNGUnit )->data.v );
    zVecValueNLFPrint( fp, zGraphEdgeHead( edge, zGNGUnit )->data.v );
    fprintf( fp, "\n" );
  }
}
