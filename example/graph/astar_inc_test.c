#include <zm/zm_graph.h>

/* a graph incrementally grown in the heuristic function during the search */

typedef struct{
  double x, y;
  bool check;
} node_data_t;
typedef struct{
  double cost;
} edge_data_t;
ZEDA_DEF_GRAPH_CLASS( node_t, edge_t, node_data_t, edge_data_t );

node_t *find_node(zGraph *graph, double x, double y)
{
  node_t *node;

  zGraphForEachNode( graph, node_t, node )
    if( node->data.x == x && node->data.y == y ) return node;
  return NULL;
}

node_t *add_node(zGraph *graph, double x, double y)
{
  node_t *node;

  if( ( node = find_node( graph, x, y ) ) ) return node;
  if( !( node = zGraphAddNode( graph, node_t ) ) ) return NULL;
  node->data.x = x;
  node->data.y = y;
  node->data.check = false;
  return node;
}

void connect(zGraph *graph, node_t *n1, node_t *n2, double c)
{
  edge_t *edge;

  if( zGraphFindEdge( graph, edge_t, n1, n2 ) ) return;
  if( ( edge = zGraphConnect( graph, edge_t, n1, n2 ) ) ) edge->data.cost = c;
}

void expand(zGraph *graph, node_t *node, double dx, double dy)
{
  connect( graph, node, add_node( graph, node->data.x + dx, node->data.y + dy ), fabs(dx) + fabs(dy) );
}

double cost(zGraphEdge *edge, void *util)
{
  return ((edge_t *)edge)->data.cost;
}

double h(zGraphNode *n, zGraphNode *g, void *util)
{
  zGraph *graph;
  node_t *node, *goal;
  double l;

  graph = (zGraph *)util;
  node = (node_t *)n;
  goal = (node_t *)g;
  l = fabs( node->data.x - goal->data.x ) + fabs( node->data.y - goal->data.y );
  if( !node->data.check ){
    node->data.check = true;
    if( l < 1.0 ){
      connect( graph, node, goal, l );
    } else{
      expand( graph, node, 1.0, 0.0 );
      expand( graph, node, 1.0, 1.0 );
      expand( graph, node, 0.0, 1.0 );
      expand( graph, node,-1.0, 1.0 );
      expand( graph, node,-1.0, 0.0 );
      expand( graph, node,-1.0,-1.0 );
      expand( graph, node, 0.0,-1.0 );
      expand( graph, node, 1.0,-1.0 );
    }
  }
  return l;
}

int main(int argc, char *argv[])
{
  zGraph graph;
  node_t *start, *goal;
  zGraphNodePtrList path;
  zGraphNodePtrListCell *cp;
  double c;

  zGraphInit( &graph, false, NULL, NULL );
  start = add_node( &graph, 0, 0 );
  goal = add_node( &graph, 5, 10 );
  c = zGraphSearchAStar( &graph, start, goal, cost, h, &graph, &path );
  zListForEach( &path, cp )
    printf( " -> (%g,%g)", ((node_t *)cp->data)->data.x, ((node_t *)cp->data)->data.y );
  printf( "\ncost = %g, %d nodes, %d edges\n", c, zGraphNodeNum(&graph), zGraphEdgeNum(&graph) );
  zListDestroy( zGraphNodePtrListCell, &path );
  zGraphDestroy( &graph );
  return 0;
}
