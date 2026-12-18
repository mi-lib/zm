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
  result = gmm.init( 3, 2 ) && zListSize( &gmm.glist ) == 3;
  gmm.destroy();
  gmm.destroy();
  zGMM empty;
  zAssert( C++::zGMM (init + destroy), result && zListIsEmpty( &gmm.glist ) && zListIsEmpty( &empty.glist ) );
  try{ zGMM g{ 0, 2 }; } catch( std::invalid_argument & ){ result_k = true; }
  try{ zGMM g{ 2, 0 }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zGMM (invalid), result_k && result_size );
  zVecListDestroy( &points );
}

int main()
{
  zRandInit();
  assert_gmm();
  return 0;
}
