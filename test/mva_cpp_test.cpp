#include <zm/zm_mva.h>

static void gen_points(zVecList *points, int n)
{
  zVec v;

  zListInit( points );
  v = zVecAlloc( 2 );
  for(int i=0; i<n; i++ ){
    zVecSetElemList( v, zRandF(-0.5,0.5) + ( i % 2 ? 5 : 0 ), zRandF(-0.5,0.5) );
    zVecListInsertHead( points, v );
  }
  zVecFree( v );
}

void assert_gmm()
{
  zVecList points;
  zGMMListCell *gc;
  bool result = true, result_k = false, result_size = false;

  gen_points( &points, 200 );
  zGMM gmm{ 2, 2 };
  result = zListSize( &gmm.glist ) == 2 && gmm.createEM( &points ) == &gmm && zIsFinite( gmm.aic() );
  zListForEach( &gmm.glist, gc )
    if( !zIsTol( gc->data.weight - 0.5, 0.1 ) ) result = false;
  zAssert( C++::zGMM (constructor + createEM), result );
  zVec c0 = zVecCreateList( 2, 0.0, 0.0 ), c1 = zVecCreateList( 2, 5.0, 0.0 ), cm = zVecCreateList( 2, 2.5, 0.0 );
  /* each Gaussian has the weight 0.5 and the variance 1/12 for both axes */
  result = gmm.size() == 2 && gmm.classify( c0 ) != gmm.classify( c1 ) && gmm.classify( c0 ) >= 0 &&
    zIsTol( gmm.pdf( c0 ) / ( 3 / zPI ) - 1, 0.3 ) && zIsTol( gmm.pdf( c1 ) / ( 3 / zPI ) - 1, 0.3 ) && gmm.pdf( cm ) < 1e-6;
  zVecFreeAtOnce( 3, c0, c1, cm );
  zAssert( C++::zGMM (pdf + classify), result );
  result = gmm.init( 3, 2 ) && zListSize( &gmm.glist ) == 3;
  gmm.destroy();
  gmm.destroy();
  zGMM empty;
  zAssert( C++::zGMM (init + destroy), result && zListIsEmpty( &gmm.glist ) && zListIsEmpty( &empty.glist ) );
  result = empty.size() == 0 && empty.pdf( zListHead(&points)->data ) == 0 && empty.classify( zListHead(&points)->data ) == -1;
  zAssert( C++::zGMM (pdf + classify of an empty model), result );
  try{ zGMM g{ 0, 2 }; } catch( std::invalid_argument & ){ result_k = true; }
  try{ zGMM g{ 2, 0 }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zGMM (invalid), result_k && result_size );
  zVecListDestroy( &points );
}

/* three separated blobs of n samples each around (0,0), (5,0) and (0,5). */
static void gen_blobs(zVecList *points, int n)
{
  zVec v;

  zListInit( points );
  v = zVecAlloc( 2 );
  for(int i=0; i<3*n; i++ ){
    zVecSetElemList( v, zRandF(-0.5,0.5) + ( i % 3 == 1 ? 5 : 0 ), zRandF(-0.5,0.5) + ( i % 3 == 2 ? 5 : 0 ) );
    zVecListInsertHead( points, v );
  }
  zVecFree( v );
}

static int total_size(const zVecMultiCluster &mc)
{
  zVecClusterListCell *cc;
  int n = 0;

  zListForEach( &mc.clist, cc ) n += cc->data.size();
  return n;
}

/* every cluster has n samples, and the core is the mean (medoid=false) or one of the samples (medoid=true). */
static bool check_blobs(const zVecMultiCluster &mc, int n, bool medoid)
{
  zVecClusterListCell *cc;
  zVecListCell *vc;
  zVec mean;
  bool result = mc.size() == 3, found;

  mean = zVecAlloc( 2 );
  zListForEach( &mc.clist, cc ){
    if( cc->data.size() != n ) result = false;
    if( medoid ){
      found = false;
      zListForEach( &cc->data.vlist, vc )
        if( zVecEqual( vc->data, cc->data.core, 0 ) ) found = true;
      if( !found ) result = false;
    } else{
      zVecListMean( &cc->data.vlist, mean );
      if( !zVecEqual( mean, cc->data.core, zTOL ) ) result = false;
    }
  }
  zVecFree( mean );
  return result;
}

void assert_multi_cluster()
{
  zVecList points;
  zVecClusterListCell *cc;
  const int n = 60;
  bool result, result_size = false;

  gen_blobs( &points, n );
  zVecMultiCluster mc{ 2 };
  result = mc.kmeansKKZ( &points, 3 ) >= 0 && check_blobs( mc, n, false );
  result = result && mc.kmeans( &points, 3 ) >= 0 && mc.size() == 3 && total_size( mc ) == 3*n; /* previous clusters are destroyed */
  zAssert( C++::zVecMultiCluster (kmeansKKZ + kmeans), result );
  result = mc.kmedoids( &points, 3 ) >= 0 && mc.size() == 3 && total_size( mc ) == 3*n;
  result = result && mc.kmeansKKZ( &points, 3 ) >= 0 && check_blobs( mc, n, true ); /* the methods remain for medoids */
  result = result && mc.setMean( 2 ) && mc.kmeansKKZ( &points, 3 ) >= 0 && check_blobs( mc, n, false );
  result = result && mc.setMedoid( 2 ) && mc.kmeansKKZ( &points, 3 ) >= 0 && check_blobs( mc, n, true );
  result = result && mc.setMean( 2 ) && mc.kmeansKKZ( &points, 3 ) >= 0 && check_blobs( mc, n, false );
  zAssert( C++::zVecMultiCluster (kmedoids + setMedoid + setMean), result );
  result = mc.meanSilhouette() > 0.8 && zIsTiny( mc.evenness() - 1 );
  zListForEach( &mc.clist, cc )
    if( !( cc->data.maxSilhouette() > 0.8 && cc->data.maxSilhouette() <= 1 ) ) result = false;
  zAssert( C++::zVecMultiCluster (meanSilhouette + evenness + maxSilhouette), result );
  result = mc.xmeansBIC( &points ) >= 0 && total_size( mc ) == 3*n;
  zAssert( C++::zVecMultiCluster (xmeansBIC), result );
  mc.destroy();
  mc.destroy();
  zVecMultiCluster mc2;
  eprintf( "(the following error message is expected.)\n" );
  result = mc.size() == 0 && mc2.size() == 0 && mc2.kmeans( &points, 3 ) == -1; /* methods are not set */
  result = result && mc2.init( 2 ) && mc2.kmeans( &points, 3 ) >= 0 && mc2.init( 2 ) && mc2.size() == 0;
  zAssert( C++::zVecMultiCluster (destroy + init), result );
  try{ zVecMultiCluster m{ 0 }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zVecMultiCluster (invalid), result_size );
  zVecListDestroy( &points );
}

int main()
{
  zRandInit();
  assert_gmm();
  assert_multi_cluster();
  return 0;
}
