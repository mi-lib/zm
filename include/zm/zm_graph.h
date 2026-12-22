/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_graph.h
 * \brief shortest path search on graphs.
 * \author Zhidao
 */

#ifndef __ZM_GRAPH_H__
#define __ZM_GRAPH_H__

#include <zm/zm_misc.h>

__BEGIN_DECLS

/* ********************************************************** */
/*! \defgroup graph shortest path search on graphs
 * \{ *//* ************************************************** */

/*! \struct zGraphNodePtrList
 * \brief list of pointers to nodes of a graph.
 */
ZEDA_DEF_LIST_CLASS( zGraphNodePtrList, zGraphNodePtrListCell, zGraphNode* );

/*! \brief find the shortest path of a graph.
 *
 * zGraphSearchAStar() finds the shortest path from a node \a start to another node \a goal of a graph
 * \a graph by A* algorithm. For a directed graph, edges are followed from the tails to the heads.
 * \a cost(edge, util) is a function that returns the cost of an edge \a edge, which has to be
 * non-negative. If the null pointer is given for \a cost, the cost of every edge is 1.
 * \a h(node, goal, util) is a function that returns a heuristic estimate of the cost from a node
 * \a node to the goal \a goal, which has to be non-negative and should not exceed the actual cost
 * for the result to be the shortest path. If the null pointer is given for \a h, the estimate is 0.
 * \a util is a pointer to arbitrary data passed to \a cost and \a h.
 * \a cost and \a h receive pointers to zGraphEdge and zGraphNode, which are to be cast to the classes
 * defined by ZEDA_DEF_GRAPH_CLASS(). \a h is called once for each node visited during the search,
 * and is allowed to add nodes and edges to \a graph.
 *
 * zGraphSearchDijkstra() finds the shortest path from \a start to \a goal of \a graph by Dijkstra's
 * method, which is the same with zGraphSearchAStar() with the null pointer for \a h.
 *
 * The resulted path is stored in \a path in the order from \a start to \a goal. \a path is initialized
 * in the functions, and has to be destroyed by zListDestroy( zGraphNodePtrListCell, path ).
 *
 * The same graph cannot be searched by more than one search at a time, since they share a workspace
 * of the nodes.
 *
 * In C++, zm::graph::searchAStar() and zm::graph::searchDijkstra() work in the same way with
 * zGraphSearchAStar() and zGraphSearchDijkstra(), respectively, where \a start and \a goal are pointers
 * to nodes of a class defined by ZEDA_DEF_GRAPH_CLASS() or to zGraphNode.
 *
 * The original papers about the algorithms are:
 * E. W. Dijkstra, A Note on Two Problems in Connexion with Graphs, Numerische Mathematik, 1,
 * pp. 269-271, 1959.
 * P. E. Hart, N. J. Nilsson, and B. Raphael, A Formal Basis for the Heuristic Determination of
 * Minimum Cost Paths, IEEE Transactions on Systems Science and Cybernetics, 4(2), pp. 100-107, 1968.
 * \return
 * zGraphSearchAStar() and zGraphSearchDijkstra() return the cost of the shortest path. If \a goal is
 * not reachable from \a start, or if they fail to allocate memory, HUGE_VAL is returned and \a path
 * is empty.
 */
__ZM_EXPORT double _zGraphSearchAStar(zGraph *graph, zGraphNode *start, zGraphNode *goal, double (* cost)(zGraphEdge*,void*), double (* h)(zGraphNode*,zGraphNode*,void*), void *util, zGraphNodePtrList *path);
#define zGraphSearchAStar(graph,start,goal,cost,h,util,path) \
  _zGraphSearchAStar( graph, zGraphNodeBase(start), zGraphNodeBase(goal), cost, h, util, path )
#define zGraphSearchDijkstra(graph,start,goal,cost,util,path) \
  zGraphSearchAStar( graph, start, goal, cost, NULL, util, path )

/*! \} */

__END_DECLS

#ifdef __cplusplus
namespace zm { namespace graph {
template<typename N> inline double searchAStar(zGraph *graph, N *start, N *goal, double (* cost)(zGraphEdge*,void*), double (* h)(zGraphNode*,zGraphNode*,void*), void *util, zGraphNodePtrList *path){
  return zGraphSearchAStar( graph, start, goal, cost, h, util, path );
}
template<typename N> inline double searchDijkstra(zGraph *graph, N *start, N *goal, double (* cost)(zGraphEdge*,void*), void *util, zGraphNodePtrList *path){
  return zGraphSearchDijkstra( graph, start, goal, cost, util, path );
}
} } /* namespace zm::graph */
#endif /* __cplusplus */

#endif /* __ZM_GRAPH_H__ */
