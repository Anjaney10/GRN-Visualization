"""Signed causal path analysis and regulatory motif discovery (FFL & feedback)."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import AggregatedEdge, ConsensusSign


def _sign_product(signs: list[ConsensusSign]) -> str:
    if any(s == ConsensusSign.CONFLICT for s in signs):
        return "ambiguous_conflict"
    if any(s == ConsensusSign.UNKNOWN for s in signs):
        return "unknown"
    product = 1
    for s in signs:
        if s == ConsensusSign.INHIBITION:
            product *= -1
    return "activation" if product > 0 else "inhibition"


@dataclass(frozen=True)
class SignedPath:
    """Directed path with propagated regulatory sign and ambiguity flags."""

    nodes: tuple[str, ...]
    edge_signs: tuple[ConsensusSign, ...]
    net_sign: str  # "activation" | "inhibition" | "ambiguous_conflict" | "unknown"
    has_conflict_edge: bool
    has_unknown_edge: bool
    min_references: int

    @property
    def length(self) -> int:
        return len(self.nodes) - 1

    @property
    def display(self) -> str:
        symbol_map = {
            ConsensusSign.ACTIVATION: " --(+)--> ",
            ConsensusSign.INHIBITION: " --(-)--> ",
            ConsensusSign.UNKNOWN: " --(?)--> ",
            ConsensusSign.CONFLICT: " --(+/-)--> ",
        }
        parts = [self.nodes[0]]
        for idx, sign in enumerate(self.edge_signs):
            parts.append(symbol_map[sign])
            parts.append(self.nodes[idx + 1])
        return "".join(parts)


@dataclass(frozen=True)
class CascadeSummary:
    """Coherence summary across all discovered paths from source to target."""

    source: str
    target: str
    total_paths: int
    activation_paths: int
    inhibition_paths: int
    ambiguous_paths: int
    coherence: str  # "coherent_activation" | "coherent_inhibition" | "incoherent" | "undetermined" | "no_path"


@dataclass(frozen=True)
class MotifReport:
    """Discovered autoregulation, 2-node feedback loops, and 3-node FFLs."""

    autoregulation: list[dict[str, str]]
    feedback_loops_2: list[dict[str, str]]
    feed_forward_loops: list[dict[str, str]]
    ffls_truncated: bool


def find_signed_paths(
    network: GRNNetwork,
    source: str,
    target: str,
    *,
    max_depth: int = 4,
    max_paths: int = 50,
) -> list[SignedPath]:
    """Find simple directed paths from ``source`` to ``target`` up to ``max_depth``."""
    src = network.resolve_symbol(source)
    tgt = network.resolve_symbol(target)
    if src is None or tgt is None or max_depth < 1 or max_paths < 1:
        return []

    edge_map: dict[tuple[str, str], AggregatedEdge] = {
        (e.source, e.target): e for e in network.aggregated_edges()
    }
    adj: dict[str, list[str]] = {}
    for s, t in edge_map:
        if s != t:
            adj.setdefault(s, []).append(t)
    for k in adj:
        adj[k].sort()

    # Special case: direct self-loop query
    if src == tgt:
        if (src, src) in edge_map:
            e = edge_map[(src, src)]
            return [
                SignedPath(
                    nodes=(src, src),
                    edge_signs=(e.consensus_sign,),
                    net_sign=_sign_product([e.consensus_sign]),
                    has_conflict_edge=e.has_conflict,
                    has_unknown_edge=(e.consensus_sign == ConsensusSign.UNKNOWN),
                    min_references=e.total_references,
                )
            ]
        return []

    found: list[SignedPath] = []
    # BFS returns shortest paths first.
    queue: deque[tuple[str, ...]] = deque([(src,)])
    while queue and len(found) < max_paths:
        path = queue.popleft()
        depth = len(path) - 1
        if depth >= max_depth:
            continue
        current = path[-1]
        for nxt in adj.get(current, ()):
            if nxt in path:
                continue
            next_path = (*path, nxt)
            if nxt == tgt:
                edges = [edge_map[(next_path[i], next_path[i + 1])] for i in range(len(next_path) - 1)]
                signs = [e.consensus_sign for e in edges]
                found.append(
                    SignedPath(
                        nodes=next_path,
                        edge_signs=tuple(signs),
                        net_sign=_sign_product(signs),
                        has_conflict_edge=any(e.has_conflict for e in edges),
                        has_unknown_edge=any(s == ConsensusSign.UNKNOWN for s in signs),
                        min_references=min(e.total_references for e in edges),
                    )
                )
                if len(found) >= max_paths:
                    break
            elif depth + 1 < max_depth:
                queue.append(next_path)
    return found


def summarize_cascade_coherence(
    source: str,
    target: str,
    paths: list[SignedPath],
) -> CascadeSummary:
    """Summarize whether definite causal paths agree or oppose each other."""
    if not paths:
        return CascadeSummary(source, target, 0, 0, 0, 0, "no_path")
    act = sum(1 for p in paths if p.net_sign == "activation")
    inh = sum(1 for p in paths if p.net_sign == "inhibition")
    amb = len(paths) - act - inh

    if act > 0 and inh > 0:
        coherence = "incoherent"
    elif act > 0:
        coherence = "coherent_activation"
    elif inh > 0:
        coherence = "coherent_inhibition"
    else:
        coherence = "undetermined"

    return CascadeSummary(
        source=source,
        target=target,
        total_paths=len(paths),
        activation_paths=act,
        inhibition_paths=inh,
        ambiguous_paths=amb,
        coherence=coherence,
    )


def _classify_ffl(ab: ConsensusSign, bc: ConsensusSign, ac: ConsensusSign) -> tuple[str, str]:
    """Classify a 3-node Feed-Forward Loop per Alon (2007) C1-C4 / I1-I4."""
    definite = {ConsensusSign.ACTIVATION, ConsensusSign.INHIBITION}
    if ab not in definite or bc not in definite or ac not in definite:
        return "Ambiguous/Unsigned FFL", "undetermined"

    s_ab = 1 if ab == ConsensusSign.ACTIVATION else -1
    s_bc = 1 if bc == ConsensusSign.ACTIVATION else -1
    s_ac = 1 if ac == ConsensusSign.ACTIVATION else -1
    indirect = s_ab * s_bc
    is_coherent = indirect == s_ac

    lookup = {
        (1, 1, 1): ("C1-FFL (coherent)", "coherent"),
        (-1, -1, 1): ("C2-FFL (coherent)", "coherent"),
        (1, -1, -1): ("C3-FFL (coherent)", "coherent"),
        (-1, 1, -1): ("C4-FFL (coherent)", "coherent"),
        (1, -1, 1): ("I1-FFL (incoherent)", "incoherent"),
        (-1, 1, 1): ("I2-FFL (incoherent)", "incoherent"),
        (1, 1, -1): ("I3-FFL (incoherent)", "incoherent"),
        (-1, -1, -1): ("I4-FFL (incoherent)", "incoherent"),
    }
    return lookup.get((s_ab, s_bc, s_ac), ("FFL", "coherent" if is_coherent else "incoherent"))


def detect_regulatory_motifs(
    network: GRNNetwork,
    *,
    max_ffls: int = 500,
) -> MotifReport:
    """Detect autoregulation, 2-node mutual feedback loops, and 3-node FFLs."""
    edge_map: dict[tuple[str, str], AggregatedEdge] = {
        (e.source, e.target): e for e in network.aggregated_edges()
    }
    adj: dict[str, set[str]] = {}
    for s, t in edge_map:
        if s != t:
            adj.setdefault(s, set()).add(t)

    autoreg: list[dict[str, str]] = []
    feedback_2: list[dict[str, str]] = []
    seen_pairs: set[tuple[str, str]] = set()

    for (s, t), edge in sorted(edge_map.items()):
        if s == t:
            if edge.consensus_sign == ConsensusSign.ACTIVATION:
                kind = "Positive autoregulation"
            elif edge.consensus_sign == ConsensusSign.INHIBITION:
                kind = "Negative autoregulation"
            elif edge.consensus_sign == ConsensusSign.CONFLICT:
                kind = "Conflicting autoregulation"
            else:
                kind = "Unsigned autoregulation"
            autoreg.append({"Gene": s, "Sign": edge.consensus_sign.value, "Motif": kind})
        elif (t, s) in edge_map:
            pair_key = (min(s, t), max(s, t))
            if pair_key in seen_pairs:
                continue
            seen_pairs.add(pair_key)
            rev = edge_map[(t, s)]
            s1, s2 = edge.consensus_sign, rev.consensus_sign
            if s1 == ConsensusSign.ACTIVATION and s2 == ConsensusSign.ACTIVATION:
                kind = "Double-positive (mutual activation)"
            elif s1 == ConsensusSign.INHIBITION and s2 == ConsensusSign.INHIBITION:
                kind = "Double-negative (toggle switch)"
            elif {s1, s2} == {ConsensusSign.ACTIVATION, ConsensusSign.INHIBITION}:
                kind = "Negative feedback loop (+ / -)"
            else:
                kind = "Ambiguous/conflicting feedback"
            feedback_2.append(
                {
                    "GeneA": pair_key[0],
                    "GeneB": pair_key[1],
                    "A_to_B": edge_map[(pair_key[0], pair_key[1])].consensus_sign.value,
                    "B_to_A": edge_map[(pair_key[1], pair_key[0])].consensus_sign.value,
                    "Motif": kind,
                }
            )

    ffls: list[dict[str, str]] = []
    truncated = False
    for a in sorted(adj.keys()):
        targets_a = adj[a]
        if len(targets_a) < 2:
            continue
        for b in sorted(targets_a):
            shared_c = sorted(targets_a.intersection(adj.get(b, set())))
            for c in shared_c:
                if c == a or c == b:
                    continue
                if len(ffls) >= max_ffls:
                    truncated = True
                    break
                ab = edge_map[(a, b)].consensus_sign
                bc = edge_map[(b, c)].consensus_sign
                ac = edge_map[(a, c)].consensus_sign
                motif_label, coherence = _classify_ffl(ab, bc, ac)
                ffls.append(
                    {
                        "Master_A": a,
                        "Relay_B": b,
                        "Target_C": c,
                        "A_to_B": ab.value,
                        "B_to_C": bc.value,
                        "A_to_C": ac.value,
                        "Motif": motif_label,
                        "Coherence": coherence,
                    }
                )
            if truncated:
                break
        if truncated:
            break

    return MotifReport(
        autoregulation=autoreg,
        feedback_loops_2=feedback_2,
        feed_forward_loops=ffls,
        ffls_truncated=truncated,
    )
