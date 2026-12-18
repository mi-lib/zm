#include <zm/zm_nle.h>

/* x^2 + y^2 = 1, x = y */
static zVec circle_f(const zVec var, zVec f, void *)
{
  zVecSetElemNC( f, 0, zSqr(zVecElemNC(var,0)) + zSqr(zVecElemNC(var,1)) - 1 );
  zVecSetElemNC( f, 1, zVecElemNC(var,0) - zVecElemNC(var,1) );
  return f;
}

void assert_nle()
{
  zVec var, ans;
  double err;
  bool result = true, result_size = false, result_f = false;

  var = zVecAlloc( 2 );
  ans = zVecCreateList( 2, sqrt(0.5), sqrt(0.5) );
  zNLE nle{ 2, 2, circle_f };
  for(int i=0; i<3; i++ ){
    switch( i ){
    case 1: nle.assignBroyden(); break;
    case 2: nle.assignLM(); break;
    default: ;
    }
    zVecSetElemList( var, 1.0, 0.5 );
    if( nle.solve( var, NULL, zTOL, zTOL, 0, &err ) < 0 || !zVecEqual( var, ans, 1.0e-6 ) ) result = false;
  }
  zAssert( C++::zNLE (NR + Broyden + LM), result );
  zNLE nle2;
  nle2.destroy();
  result = nle2.create( 2, 2, circle_f ) != NULL;
  zVecSetElemList( var, 1.0, 0.5 );
  result = result && nle2.solve( var, NULL, zTOL, zTOL, 0 ) >= 0 && zVecEqual( var, ans, 1.0e-6 );
  nle2.destroy();
  nle2.destroy();
  try{ zNLE n{ 0, 2, circle_f }; } catch( std::invalid_argument & ){ result_size = true; }
  try{ zNLE n{ 2, 2, NULL }; } catch( std::invalid_argument & ){ result_f = true; }
  zAssert( C++::zNLE (create + destroy + invalid), result && result_size && result_f );
  zVecFree( var );
  zVecFree( ans );
}

int main()
{
  assert_nle();
  return 0;
}
