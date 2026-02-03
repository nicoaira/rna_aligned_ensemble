from __future__ import annotations

from typing import Dict, List, Optional, Tuple

try:  # Optional SciPy dependency
    from scipy.cluster.hierarchy import linkage, fcluster  # type: ignore
    from scipy.spatial.distance import squareform  # type: ignore
except ModuleNotFoundError:  # pragma: no cover
    linkage = None
    fcluster = None
    squareform = None


def levenshtein(a: str, b: str) -> int:
    if a == b:
        return 0
    if not a:
        return len(b)
    if not b:
        return len(a)
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        curr = [i]
        for j, cb in enumerate(b, start=1):
            cost = 0 if ca == cb else 1
            curr.append(min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost))
        prev = curr
    return prev[-1]


def cluster_shapes(
    shapes: List[str],
    weights: List[int],
    threshold: Optional[float] = None,
    max_clusters: Optional[int] = None,
) -> List[List[int]]:
    n = len(shapes)
    if n == 0:
        return []
    if n == 1:
        return [[0]]

    if linkage is None or fcluster is None or squareform is None:
        return [[i] for i in range(n)]

    dist_matrix = [[0.0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(levenshtein(shapes[i], shapes[j]))
            dist_matrix[i][j] = d
            dist_matrix[j][i] = d

    condensed = squareform(dist_matrix)
    Z = linkage(condensed, method="average")

    if max_clusters is not None and max_clusters > 0:
        labels = fcluster(Z, max_clusters, criterion="maxclust")
    elif threshold is not None:
        labels = fcluster(Z, threshold, criterion="distance")
    else:
        labels = list(range(1, n + 1))

    clusters: Dict[int, List[int]] = {}
    for idx, lab in enumerate(labels):
        clusters.setdefault(int(lab), []).append(idx)
    return list(clusters.values())


def weighted_medoid(cluster: List[int], shapes: List[str], weights: List[int], dist_matrix: List[List[float]]) -> int:
    best_idx = cluster[0]
    best_score = None
    for idx in cluster:
        score = 0.0
        for j in cluster:
            score += dist_matrix[idx][j] * weights[j]
        if best_score is None or score < best_score:
            best_score = score
            best_idx = idx
    return best_idx
