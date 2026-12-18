#include <zm/zm_opt.h>

static double quad_eval(const zVec var, void *)
{
  return zSqr( zVecElemNC(var,0) - 1 ) + 2*zSqr( zVecElemNC(var,1) + 0.5 );
}

void assert_opt_dm()
{
  zVec var, ans;
  double eval;
  bool result = true, result_dim = false, result_eval = false;

  var = zVecAlloc( 2 );
  ans = zVecCreateList( 2, 1.0, -0.5 );
  zOptDM opt{ 2, quad_eval };
  for(int i=0; i<4; i++ ){
    switch( i ){
    case 1: opt.assignLM(); break;
    case 2: opt.assignVM(); break;
    case 3: opt.assignCG(); break;
    default: ;
    }
    zVecSetElemList( var, 3.0, 2.0 );
    if( opt.solve( var, NULL, zTOL, 0, &eval ) < 0 || !zVecEqual( var, ans, 1.0e-4 ) || !zIsTol( eval, 1.0e-8 ) ) result = false;
  }
  zAssert( C++::zOptDM (SD + LM + VM + CG), result );
  zOptDM opt2;
  opt2.destroy();
  result = opt2.create( 2, quad_eval ) != NULL;
  opt2.setTolGrad( 0 );
  zVecSetElemList( var, 3.0, 2.0 );
  result = result && opt2.solve( var, NULL, zTOL, 0 ) >= 0 && zVecEqual( var, ans, 1.0e-4 );
  opt2.destroy();
  opt2.destroy();
  try{ zOptDM o{ 0, quad_eval }; } catch( std::invalid_argument & ){ result_dim = true; }
  try{ zOptDM o{ 2, NULL }; } catch( std::invalid_argument & ){ result_eval = true; }
  zAssert( C++::zOptDM (create + destroy + invalid), result && result_dim && result_eval );
  zVecFree( var );
  zVecFree( ans );
}

void assert_opt_ga()
{
  zVec min, max, ans, wrong;
  double eval;
  bool result, result_f = false, result_bound = false, result_pop = false;

  min = zVecCreateList( 2, -2.0, -2.0 );
  max = zVecCreateList( 2,  2.0,  2.0 );
  wrong = zVecAlloc( 3 );
  ans = zVecAlloc( 2 );
  zOptGA ga{ quad_eval, NULL, min, max, 50 };
  eval = ga.solve( ans, NULL, 300 );
  result = ga.population == 50 && zIsTiny( eval - quad_eval( ans, NULL ) ) && eval < 0.1;
  zAssert( C++::zOptGA (solve), result );
  result = ga.create( quad_eval, NULL, min, max, 20 ) && ga.population == 20;
  ga.destroy();
  ga.destroy();
  zAssert( C++::zOptGA (create + destroy), result && ga.population == 0 && !ga.individual );
  try{ zOptGA g{ NULL, NULL, min, max }; } catch( std::invalid_argument & ){ result_f = true; }
  try{ zOptGA g{ quad_eval, NULL, min, wrong }; } catch( std::invalid_argument & ){ result_bound = true; }
  try{ zOptGA g{ quad_eval, NULL, min, max, 0 }; } catch( std::invalid_argument & ){ result_pop = true; }
  zAssert( C++::zOptGA (invalid), result_f && result_bound && result_pop );
  zVecFreeAtOnce( 4, min, max, ans, wrong );
}

int main()
{
  zRandInit();
  assert_opt_dm();
  assert_opt_ga();
  return 0;
}
