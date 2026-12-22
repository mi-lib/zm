#include <zm/zm_graph.h>
#include <zm/zm_rrt.h>
#include <zm/zm_graph_gng.h>

struct node_data_t{ double x, y; };
struct edge_data_t{ double cost; };
ZEDA_DEF_GRAPH_CLASS( node_t, edge_t, node_data_t, edge_data_t );

static double edge_cost(zGraphEdge *edge, void *){ return ((edge_t *)edge)->data.cost; }
static double h(zGraphNode *n, zGraphNode *g, void *){
  return fabs( ((node_t *)n)->data.x - ((node_t *)g)->data.x ) + fabs( ((node_t *)n)->data.y - ((node_t *)g)->data.y );
}

void assert_graph_search()
{
  static const double xy[4][2] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
  node_t *node[4];
  zGraphNodePtrList path;
  double cost;
  bool result;

  zGraph graph{ true };
  for( int i=0; i<4; i++ ){
    node[i] = node_t::add( &graph );
    node[i]->data = { xy[i][0], xy[i][1] };
  }
  /* directed square 0 -> 1 -> 2 -> 3 -> 0 with a diagonal 0 -> 2 */
  node[0]->connect( &graph, node[1] )->data.cost = 1;
  node[1]->connect( &graph, node[2] )->data.cost = 1;
  node[2]->connect( &graph, node[3] )->data.cost = 1;
  node[3]->connect( &graph, node[0] )->data.cost = 1;
  node[0]->connect( &graph, node[2] )->data.cost = 3;
  cost = zGraphSearchAStar( &graph, node[0], node[3], edge_cost, h, NULL, &path );
  result = cost == 3 && zListSize( &path ) == 4 && path.tail()->data == node[0]->base() && path.head()->data == node[3]->base();
  zListDestroy( zGraphNodePtrListCell, &path );
  cost = zGraphSearchDijkstra( &graph, node[3], node[0], edge_cost, NULL, &path );
  result = result && cost == 1 && zListSize( &path ) == 2;
  zListDestroy( zGraphNodePtrListCell, &path );
  zAssert( C++::zGraphSearchAStar/Dijkstra, result );
  cost = zm::graph::searchAStar( &graph, node[0], node[3], edge_cost, h, NULL, &path );
  result = cost == 3 && zListSize( &path ) == 4 && path.tail()->data == node[0]->base() && path.head()->data == node[3]->base();
  zListDestroy( zGraphNodePtrListCell, &path );
  cost = zm::graph::searchDijkstra( &graph, node[3]->base(), node[0]->base(), edge_cost, NULL, &path );
  result = result && cost == 1 && zListSize( &path ) == 2;
  zListDestroy( zGraphNodePtrListCell, &path );
  cost = zm::graph::searchDijkstra( &graph, node[1], node[0], NULL, NULL, &path );
  result = result && cost == 3 && zListSize( &path ) == 4; /* every edge costs 1 */
  zListDestroy( zGraphNodePtrListCell, &path );
  zAssert( C++::zm::graph::searchAStar/searchDijkstra, result );
}

static bool goal_check(zVec v, void *)
{
  return zVecElemNC(v,0) > 4 && zVecElemNC(v,1) > 4;
}

void assert_rrt()
{
  zVec min, max, start, wrong;
  zVecList path;
  double cost;
  bool result, result_bound = false, result_eps = false;

  min = zVecCreateList( 2, -5.0, -5.0 );
  max = zVecCreateList( 2,  5.0,  5.0 );
  start = zVecCreateList( 2, -4.0, -4.0 );
  wrong = zVecAlloc( 3 );
  zRRT rrt{ min, max, 0.5, NULL, NULL, NULL, goal_check };
  result = rrt.findPath( start, 0, NULL, &path, &cost ) && !zListIsEmpty( &path ) &&
    goal_check( zListHead(&path)->data, NULL ) && zVecEqual( zListTail(&path)->data, start, zTOL ) && cost > 0;
  zVecListDestroy( &path );
  zAssert( C++::zRRT (findPath), result );
  rrt.init( min, max, 0.5, NULL, NULL, NULL, goal_check );
  result = zListIsEmpty( &rrt.slist ) && rrt.findPathOpt( start, 0, NULL, &path, &cost ) && !zListIsEmpty( &path );
  zVecListDestroy( &path );
  rrt.destroy();
  rrt.destroy();
  zAssert( C++::zRRT (init + findPathOpt + destroy), result && zListIsEmpty( &rrt.slist ) );
  try{ zRRT r{ min, wrong, 0.5 }; } catch( std::invalid_argument & ){ result_bound = true; }
  try{ zRRT r{ min, max, 0 }; } catch( std::invalid_argument & ){ result_eps = true; }
  zAssert( C++::zRRT (invalid), result_bound && result_eps );
  zVecFreeAtOnce( 4, min, max, start, wrong );
}

void assert_gng()
{
  zVecData points;
  zVec v;
  bool result = true, result_dim = false;

  points.initArray( 2, 200 );
  v = zVecAlloc( 2 );
  for(int i=0; i<200; i++ ){
    zVecSetElemList( v, zRandF(0,1), zRandF(0,1) );
    points.add( v );
  }
  zGNG gng{ 2, NULL, &points };
  gng.setBatchTrialSize( 10 );
  for(int i=0; i<100; i++ )
    if( !gng.update( &points ) ) result = false;
  result = result && gng.unitNum() > 2 && gng.edgeNum() > 0;
  zAssert( C++::zGNG (update), result );
  gng.destroy();
  result = gng.unitNum() == 0 && gng.edgeNum() == 0 && !gng._v;
  gng.destroy();
  result = result && gng.init( 2, NULL, &points ) && gng.unitNum() == 2 && gng.edgeNum() == 1;
  zAssert( C++::zGNG (destroy + init), result );
  try{ zGNG g{ 0, NULL, &points }; } catch( std::invalid_argument & ){ result_dim = true; }
  zAssert( C++::zGNG (invalid), result_dim );
  result = false;
  points.clear();
  points.add( v );
  points.add( v );
  zEchoOff();
  try{ zGNG g{ 2, NULL, &points }; } catch( zm::sampling_error & ){ result = true; }
  zEchoOn();
  zAssert( C++::zGNG (sampling error), result );
  zVecFree( v );
}

int main()
{
  zRandInit();
  assert_graph_search();
  assert_rrt();
  assert_gng();
  return 0;
}
