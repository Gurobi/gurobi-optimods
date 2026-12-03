"""
Minimum Cost Flow
-----------------
"""

import logging
from dataclasses import dataclass
from typing import ClassVar

import gurobipy as gp
import gurobipy_pandas as gppd  # noqa: F401
import numpy as np
import pandas as pd
import scipy.sparse as sp
from gurobipy import GRB

try:
    import networkx as nx
except ImportError:
    nx = None

from gurobi_optimods.utils import _LimitedTuple, optimod

logger = logging.getLogger(__name__)


@dataclass
class MinCostFlowResult(_LimitedTuple):
    """
    Data class representing the result of a minimum cost flow problem.

    Attributes
    ----------
    cost : float
        Cost of the minimum cost flow.
    flow
        The flow in the solution. Its type depends on the function: a Series
        indexed by arc (pandas), a sparse array (scipy), or a subgraph of the
        input graph (networkx).
    """

    cost: float
    flow: object
    _tuple_attrs: ClassVar[tuple[str, ...]] = ("cost", "flow")


@optimod()
def min_cost_flow_pandas(
    arc_data: pd.DataFrame, demand_data: pd.DataFrame, *, create_env
):
    """Solve the minimum cost flow problem for a given graph.

    The inputs adhere to the following structure::

        arc_data = pd.DataFrame(
            [
                {"from": 0, "to": 1, "capacity": 16, "cost": 0}, {"from": 1,
                "to": 2, "capacity": 10, "cost": 0},
            ]
        ).set_index(["from", "to"])

        demand_data = pd.DataFrame(
            [{"node": 0, "demand": -1}, {"node": 2, "demand": 1}]
        ).set_index("node")

    Parameters
    ----------
    arc_data : DataFrame
        DataFrame with graph and respective attributes. These must include
        ``"from"``, ``"to"`` nodes used as index as well as ``"capacity"``, and
        ``"cost"`` columns.
    demand_data : DataFrame
        DataFrame with node demand information. These must include indexed by
        ``"node"``, and include the ``"demand"`` column. This value can be
        positive (requesting flow) or negative (supplying flow).

    Returns
    -------
    result : MinCostFlowResult
        * ``result.cost``: Cost of the minimum cost flow.
        * ``result.flow``: Flow on each arc in the solution (Series).
    """
    with create_env() as env, gp.Model(env=env) as model:
        model.ModelSense = GRB.MINIMIZE

        source_label, target_label = arc_data.index.names

        arc_data = arc_data.reset_index()

        arc_df = arc_data.gppd.add_vars(model, ub="capacity", obj="cost", name="flow")

        balance_df = (
            pd.DataFrame(
                {
                    "inflow": arc_df.groupby(target_label)["flow"].sum(),
                    "outflow": arc_df.groupby(source_label)["flow"].sum(),
                    "demand": demand_data["demand"],
                }
            )
            .fillna(0)  # zero fill (some nodes have no in, out, or demand)
            .gppd.add_constrs(model, "inflow - outflow == demand", name="balance")
        )
        logger.info(
            f"Solving min-cost flow with {len(balance_df)} nodes and "
            f"{len(arc_data)} edges"
        )
        model.optimize()

        if model.Status in [GRB.INFEASIBLE, GRB.INF_OR_UNBD]:
            raise ValueError("Unsatisfiable flows")

        arc_df = arc_df.set_index([source_label, target_label])
        return MinCostFlowResult(model.ObjVal, arc_df["flow"].gppd.X)


@optimod()
def min_cost_flow_scipy(
    G: sp.spmatrix,
    capacities: sp.spmatrix,
    costs: sp.spmatrix,
    demands: np.ndarray,
    *,
    create_env,
):
    """Solve the minimum cost flow problem for a given graph.

    Parameters
    ----------
    G : spmatrix
        Adjacency matrix of the graph.
    capacities : spmatrix
        Matrix containing capacities for each edge.
    costs : spmatrix
        Matrix containing costs for each edge.
    demands : ndarray
        Array containing the demand for each node.

    Returns
    -------
    result : MinCostFlowResult
        * ``result.cost``: Cost of the minimum cost flow.
        * ``result.flow``: Flow on each edge in the solution (sparse array).
    """
    G = G.tocoo()

    edge_source = G.row
    edge_target = G.col

    capacities = capacities.tocoo()
    capacities = capacities.data

    costs = costs.tocoo()
    costs = costs.data

    # Create incidence matrix from edge lists.
    indices = np.column_stack((edge_source, edge_target)).reshape(-1, order="C")
    indptr = np.arange(0, 2 * edge_source.shape[0] + 2, 2)
    ones = np.ones(edge_source.shape)
    data = np.column_stack((ones * -1.0, ones)).reshape(-1, order="C")

    A = sp.csc_array((data, indices, indptr))

    logger.info("Solving min-cost flow with {0} nodes and {1} edges".format(*A.shape))

    # Solve model with gurobi, return cost and flows
    with create_env() as env, gp.Model(env=env) as model:
        x = model.addMVar(A.shape[1], lb=0, obj=costs, name="x")
        model.addConstr(x <= capacities, name="capacity")
        model.addMConstr(A, x, GRB.EQUAL, demands, name="flow")
        model.optimize()
        if model.Status in [GRB.INFEASIBLE, GRB.INF_OR_UNBD]:
            raise ValueError("Unsatisfiable flows")
        # Filter + create scipy output matrix
        select = x.X > 0.5
        edge_source_result = edge_source[select]
        edge_target_result = edge_target[select]
        arg = (x.X[select], (edge_source_result, edge_target_result))
        return MinCostFlowResult(
            model.ObjVal, sp.coo_array(arg, dtype=float, shape=G.shape)
        )


@optimod()
def min_cost_flow_networkx(G, *, create_env):
    """Solve the minimum cost flow problem for a given graph.

    Parameters
    ----------
    G : DiGraph
        Graph with edge attributes ``capacity`` and ``cost``, as well as node
        attributes ``demand``.

    Returns
    -------
    result : MinCostFlowResult
        * ``result.cost``: Cost of the minimum cost flow.
        * ``result.flow``: Subgraph of the original graph specifying the flow.
    """
    logger.info(
        f"Solving min-cost flow with {len(G.nodes)} nodes and {len(G.edges)} edges"
    )
    with create_env() as env, gp.Model(env=env) as model:
        use_multigraph = isinstance(G, nx.MultiGraph)

        G = nx.MultiDiGraph(G)

        edges, capacities, costs = gp.multidict(
            {
                (i, j, idx): [d["capacity"], d["cost"]]
                for i, j, idx, d in G.edges(data=True, keys=True)
            }
        )

        nodes = list(G.nodes(data=True))
        x = {
            (i, j, idx): model.addVar(
                name=f"flow[{i},{j},{idx}]",
                ub=capacities[i, j, idx],
                obj=costs[i, j, idx],
            )
            for i, j, idx in edges
        }

        flow_constrs = {}
        for n, data in nodes:
            flow_constrs[n] = model.addConstr(
                (
                    gp.quicksum(x[ie] for ie in G.in_edges(n, keys=True))
                    - gp.quicksum(x[oe] for oe in G.out_edges(n, keys=True))
                    == data["demand"]
                ),
                name=f"flow_balance[{n}]",
            )

        model.optimize()

        if model.Status in [GRB.INFEASIBLE, GRB.INF_OR_UNBD]:
            raise ValueError("Unsatisfiable flows")

        # Create a new Graph with selected edges in the matching
        resulting_flow = nx.MultiDiGraph() if use_multigraph else nx.DiGraph()
        resulting_flow.add_nodes_from(nodes)
        resulting_flow.add_edges_from(
            [(edge[0], edge[1], {"flow": v.X}) for edge, v in x.items() if v.X > 0.1]
        )

        return MinCostFlowResult(model.ObjVal, resulting_flow)
