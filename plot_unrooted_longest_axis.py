#!/usr/bin/env python3
"""
Draw an unrooted tree using the longest terminal pair as a horizontal axis.

This script does NOT midpoint-root the tree. It only borrows the "longest
terminal pair" idea to define a stable backbone for plotting. The longest
pair is drawn as a horizontal axis, while the remaining branches are laid
out as side subtrees above and below that axis.

Backbone annotations:
1. The total distance between the longest terminal pair.
2. The branch length of every edge on the backbone.
3. The terminal sample counts for every backbone edge.
4. Local export files listing sample IDs on both sides of each backbone edge.

Layout improvements:
1. Tiny branch-length trees no longer get excessive white margins.
2. Off-axis subtrees get a small minimum visual height so zero-length edges
   do not collapse onto the backbone.
3. Backbone labels are stacked automatically when multiple backbone edges
   share the same or almost the same x position.

For sample counts on a backbone edge:
- split: show "left|right", meaning the number of terminals on both sides
  if that edge is cut.
- minor: show the smaller side only.
- major: show the larger side only.

Requirements:
    pip install biopython matplotlib

Example:
    python plot_unrooted_longest_axis.py ^
        --input p_dis_2.nwk ^
        --output p_dis_2_longest_axis.png ^
        --tick-step 0.01 ^
        --count-mode split ^
        --also-pdf
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean

try:
    import matplotlib.pyplot as plt
    from Bio import Phylo
except ImportError as exc:
    raise SystemExit(
        "Missing dependency. Please run: pip install biopython matplotlib"
    ) from exc

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42


BACKBONE_COLOR = "#c23b23"
UP_COLOR = "#4c78a8"
DOWN_COLOR = "#54a24b"
TEXT_COLOR = "#222222"
SUBTEXT_COLOR = "#666666"
LABEL_BBOX = {"boxstyle": "round,pad=0.2", "fc": "white", "ec": "none", "alpha": 0.85}


def parse_figsize(raw: str) -> tuple[float, float]:
    parts = [part.strip() for part in raw.split(",")]
    if len(parts) != 2:
        raise argparse.ArgumentTypeError("figsize must be WIDTH,HEIGHT")
    try:
        width = float(parts[0])
        height = float(parts[1])
    except ValueError as exc:
        raise argparse.ArgumentTypeError("figsize must be WIDTH,HEIGHT") from exc
    if width <= 0 or height <= 0:
        raise argparse.ArgumentTypeError("figsize must be positive")
    return width, height


def fmt_float(value: float, decimals: int) -> str:
    text = f"{value:.{decimals}f}"
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text


def edge_key(node_a: int, node_b: int) -> tuple[int, int]:
    return (node_a, node_b) if node_a < node_b else (node_b, node_a)


def build_graph(newick_file: Path):
    tree = Phylo.read(str(newick_file), "newick")
    graph: dict[int, list[tuple[int, float]]] = defaultdict(list)
    labels: dict[int, str] = {}
    terminals: set[int] = set()

    def visit(clade) -> None:
        node = id(clade)
        graph[node]
        labels[node] = (clade.name or "").strip()
        if clade.is_terminal():
            terminals.add(node)
        for child in clade.clades:
            child_node = id(child)
            weight = float(child.branch_length or 0.0)
            graph[node].append((child_node, weight))
            graph[child_node].append((node, weight))
            visit(child)

    visit(tree.root)

    leaf_labels: dict[int, str] = {}
    unnamed_index = 1
    for node in terminals:
        label = labels[node]
        if not label:
            label = f"leaf_{unnamed_index}"
            unnamed_index += 1
        leaf_labels[node] = label

    edge_weights: dict[tuple[int, int], float] = {}
    for node, neighbors in graph.items():
        for neighbor, weight in neighbors:
            edge_weights[edge_key(node, neighbor)] = weight

    return tree, graph, terminals, labels, leaf_labels, edge_weights


def walk_tree(graph: dict[int, list[tuple[int, float]]], start: int):
    parent: dict[int, int | None] = {start: None}
    parent_edge: dict[int, float] = {start: 0.0}
    distance: dict[int, float] = {start: 0.0}
    order: list[int] = []
    stack = [start]

    while stack:
        node = stack.pop()
        order.append(node)
        for neighbor, weight in graph[node]:
            if neighbor == parent[node]:
                continue
            if neighbor in parent:
                continue
            parent[neighbor] = node
            parent_edge[neighbor] = weight
            distance[neighbor] = distance[node] + weight
            stack.append(neighbor)

    return distance, parent, parent_edge, order


def farthest_terminal(graph, terminals: set[int], start: int):
    distance, parent, parent_edge, order = walk_tree(graph, start)
    terminal = max(terminals, key=lambda node: distance[node])
    return terminal, distance, parent, parent_edge, order


def longest_terminal_pair(graph, terminals: set[int]):
    start = next(iter(terminals))
    terminal_a, _, _, _, _ = farthest_terminal(graph, terminals, start)
    terminal_b, dist_from_a, parent, parent_edge, order = farthest_terminal(
        graph, terminals, terminal_a
    )

    path = [terminal_b]
    current = terminal_b
    while parent[current] is not None:
        current = parent[current]
        path.append(current)
    path.reverse()

    return terminal_a, terminal_b, dist_from_a[terminal_b], path, parent, parent_edge, order


def build_children(parent: dict[int, int | None]) -> dict[int, list[int]]:
    children: dict[int, list[int]] = defaultdict(list)
    for node, node_parent in parent.items():
        if node_parent is not None:
            children[node_parent].append(node)
    return children


def compute_subtree_terminal_counts(
    order: list[int], children: dict[int, list[int]], terminals: set[int]
) -> dict[int, int]:
    counts = {node: (1 if node in terminals else 0) for node in order}
    for node in reversed(order):
        for child in children.get(node, []):
            counts[node] += counts[child]
    return counts


def compute_path_positions(
    path: list[int], edge_weights: dict[tuple[int, int], float]
) -> tuple[dict[int, float], list[tuple[int, int, float]]]:
    x_on_path = {path[0]: 0.0}
    segments: list[tuple[int, int, float]] = []
    for left, right in zip(path, path[1:]):
        length = edge_weights[edge_key(left, right)]
        x_on_path[right] = x_on_path[left] + length
        segments.append((left, right, length))
    return x_on_path, segments


def choose_component_sides(
    path: list[int],
    graph: dict[int, list[tuple[int, float]]],
    path_set: set[int],
    x_on_path: dict[int, float],
    subtree_counts: dict[int, int],
) -> list[dict[str, int | float]]:
    grouped: dict[int, list[dict[str, int | float]]] = defaultdict(list)

    for node in path:
        for neighbor, _ in graph[node]:
            if neighbor in path_set:
                continue
            grouped[node].append(
                {
                    "attach": node,
                    "root": neighbor,
                    "attach_x": x_on_path[node],
                    "leaf_count": subtree_counts[neighbor],
                }
            )

    components: list[dict[str, int | float]] = []
    up_load = 0
    down_load = 0

    for node in sorted(grouped, key=lambda value: x_on_path[value]):
        node_components = sorted(
            grouped[node], key=lambda item: int(item["leaf_count"]), reverse=True
        )
        for index, component in enumerate(node_components):
            if index == 0:
                side = 1 if up_load <= down_load else -1
            else:
                previous_side = int(node_components[index - 1]["side"])
                side = -previous_side
            component["side"] = side
            if side > 0:
                up_load += int(component["leaf_count"])
            else:
                down_load += int(component["leaf_count"])
            components.append(component)

    components.sort(key=lambda item: (float(item["attach_x"]), int(item["side"])))
    return components


def layout_side_subtree(
    root: int,
    children: dict[int, list[int]],
    parent_edge: dict[int, float],
    tip_spacing: float,
    min_edge_display_length: float,
) -> tuple[dict[int, float], dict[int, float]]:
    local_x: dict[int, float] = {}
    local_y: dict[int, float] = {}
    leaf_order: list[int] = []

    def assign_x(node: int) -> None:
        node_children = children.get(node, [])
        if not node_children:
            local_x[node] = len(leaf_order) * tip_spacing
            leaf_order.append(node)
            return
        for child in node_children:
            assign_x(child)
        local_x[node] = mean(local_x[child] for child in node_children)

    assign_x(root)
    shift = local_x[root]
    for node in list(local_x):
        local_x[node] -= shift

    local_y[root] = max(parent_edge[root], min_edge_display_length)
    stack = [root]
    while stack:
        node = stack.pop()
        for child in children.get(node, []):
            local_y[child] = local_y[node] + max(parent_edge[child], min_edge_display_length)
            stack.append(child)

    return local_x, local_y


def iter_component_nodes(root: int, children: dict[int, list[int]]):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        for child in children.get(node, []):
            stack.append(child)


def draw_orthogonal_edge(
    ax,
    x_parent: float,
    y_parent: float,
    x_child: float,
    y_child: float,
    color: str,
    line_width: float,
    alpha: float,
    zorder: int,
) -> None:
    if not math.isclose(x_parent, x_child):
        ax.plot(
            [x_parent, x_child],
            [y_parent, y_parent],
            color=color,
            lw=line_width,
            alpha=alpha,
            solid_capstyle="round",
            zorder=zorder,
        )
    ax.plot(
        [x_child, x_child],
        [y_parent, y_child],
        color=color,
        lw=line_width,
        alpha=alpha,
        solid_capstyle="round",
        zorder=zorder,
    )


def annotate_point_offset(
    ax,
    x: float,
    y: float,
    text: str,
    dx: float = 0.0,
    dy: float = 0.0,
    bbox=None,
    **kwargs,
) -> None:
    ax.annotate(
        text,
        xy=(x, y),
        xytext=(dx, dy),
        textcoords="offset points",
        bbox=bbox,
        annotation_clip=False,
        **kwargs,
    )


def assign_overlap_rows(x_positions: list[float], tolerance: float) -> list[int]:
    if not x_positions:
        return []

    rows = [0] * len(x_positions)
    ordered = sorted(range(len(x_positions)), key=lambda index: x_positions[index])
    cluster: list[int] = []
    cluster_anchor = x_positions[ordered[0]]

    for index in ordered:
        x_value = x_positions[index]
        if cluster and abs(x_value - cluster_anchor) > tolerance:
            for row, cluster_index in enumerate(cluster):
                rows[cluster_index] = row
            cluster = [index]
            cluster_anchor = x_value
            continue

        cluster.append(index)
        if len(cluster) == 1:
            cluster_anchor = x_value

    for row, cluster_index in enumerate(cluster):
        rows[cluster_index] = row

    return rows


def compress_centered_x(
    x_positions: dict[int, float],
    target_width: float,
) -> dict[int, float]:
    if not x_positions:
        return {}

    current_min = min(x_positions.values())
    current_max = max(x_positions.values())
    current_width = current_max - current_min
    if current_width <= 1e-12 or target_width <= 0:
        return dict(x_positions)

    scale = min(1.0, target_width / current_width)
    return {node: value * scale for node, value in x_positions.items()}


def resolve_ticks(total_length: float, tick_step: float | None, tick_values: str | None):
    if tick_values:
        tick_candidates = {0.0, total_length}
        for raw in tick_values.split(","):
            raw = raw.strip()
            if raw:
                tick_candidates.add(float(raw))
        ticks = sorted(
            value for value in tick_candidates if 0.0 <= value <= total_length
        )
    else:
        if tick_step is None:
            tick_step = total_length / 10.0 if total_length > 0 else 1.0
        if tick_step <= 0:
            raise ValueError("tick_step must be positive")
        tick_count = int(math.floor(total_length / tick_step))
        ticks = [index * tick_step for index in range(tick_count + 1)]
        if not ticks or not math.isclose(ticks[-1], total_length):
            ticks.append(total_length)

    deduped: list[float] = []
    for value in ticks:
        if not deduped or not math.isclose(value, deduped[-1], rel_tol=1e-9, abs_tol=1e-12):
            deduped.append(value)
    return deduped


def derive_pdf_output_path(output_file: Path) -> Path:
    if output_file.suffix.lower() == ".pdf":
        return output_file
    return output_file.with_suffix(".pdf")


def derive_backbone_sample_output_paths(output_file: Path) -> tuple[Path, Path]:
    stem = output_file.stem
    directory = output_file.parent
    tsv_path = directory / f"{stem}_backbone_branch_samples.tsv"
    txt_path = directory / f"{stem}_backbone_branch_samples.txt"
    return tsv_path, txt_path


def compute_subtree_terminal_nodes(
    order: list[int], children: dict[int, list[int]], terminals: set[int]
) -> dict[int, set[int]]:
    subtree_nodes = {node: ({node} if node in terminals else set()) for node in order}
    for node in reversed(order):
        for child in children.get(node, []):
            subtree_nodes[node].update(subtree_nodes[child])
    return subtree_nodes


def write_backbone_branch_sample_files(
    output_file: Path,
    segments: list[tuple[int, int, float]],
    terminals: set[int],
    leaf_labels: dict[int, str],
    subtree_terminal_nodes: dict[int, set[int]],
    x_coords: dict[int, float],
    terminal_a: int,
    terminal_b: int,
    diameter: float,
    decimals: int,
) -> list[Path]:
    tsv_path, txt_path = derive_backbone_sample_output_paths(output_file)
    all_terminal_nodes = set(terminals)
    pair_label = f"{leaf_labels[terminal_a]} <-> {leaf_labels[terminal_b]}"

    tsv_lines = [
        "\t".join(
            [
                "branch_index",
                "axis_start",
                "axis_end",
                "axis_mid",
                "branch_length",
                "left_count",
                "right_count",
                "left_backbone_endpoint",
                "right_backbone_endpoint",
                "left_samples",
                "right_samples",
            ]
        )
    ]

    txt_lines = [
        f"Longest terminal pair: {pair_label}",
        f"Longest pair distance: {fmt_float(diameter, decimals)}",
        f"Backbone branch count: {len(segments)}",
        "",
    ]

    for branch_index, (left, right, branch_length) in enumerate(segments, start=1):
        right_nodes = subtree_terminal_nodes[right]
        left_nodes = all_terminal_nodes - right_nodes

        left_samples = sorted(leaf_labels[node] for node in left_nodes)
        right_samples = sorted(leaf_labels[node] for node in right_nodes)

        axis_start = x_coords[left]
        axis_end = x_coords[right]
        axis_mid = (axis_start + axis_end) / 2.0
        left_endpoint = leaf_labels[left] if left in terminals else "internal"
        right_endpoint = leaf_labels[right] if right in terminals else "internal"

        tsv_lines.append(
            "\t".join(
                [
                    str(branch_index),
                    fmt_float(axis_start, decimals),
                    fmt_float(axis_end, decimals),
                    fmt_float(axis_mid, decimals),
                    fmt_float(branch_length, decimals),
                    str(len(left_samples)),
                    str(len(right_samples)),
                    left_endpoint,
                    right_endpoint,
                    ",".join(left_samples),
                    ",".join(right_samples),
                ]
            )
        )

        txt_lines.extend(
            [
                f"[Branch {branch_index}]",
                f"Axis interval: {fmt_float(axis_start, decimals)} -> {fmt_float(axis_end, decimals)}",
                f"Axis midpoint: {fmt_float(axis_mid, decimals)}",
                f"Branch length: {fmt_float(branch_length, decimals)}",
                f"Left endpoint: {left_endpoint}",
                f"Right endpoint: {right_endpoint}",
                f"Left side count: {len(left_samples)}",
                f"Left side samples: {', '.join(left_samples)}",
                f"Right side count: {len(right_samples)}",
                f"Right side samples: {', '.join(right_samples)}",
                "",
            ]
        )

    tsv_path.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")
    txt_path.write_text("\n".join(txt_lines), encoding="utf-8")
    return [tsv_path, txt_path]


def format_branch_count(left_count: int, right_count: int, count_mode: str) -> str:
    if count_mode == "split":
        return f"{left_count}|{right_count}"
    if count_mode == "minor":
        return str(min(left_count, right_count))
    if count_mode == "major":
        return str(max(left_count, right_count))
    raise ValueError(f"Unsupported count mode: {count_mode}")


def add_terminal_labels(
    ax,
    terminals: set[int],
    leaf_labels: dict[int, str],
    x_coords: dict[int, float],
    y_coords: dict[int, float],
    font_size: float,
    offset_points: float,
    highlight_nodes: set[int],
) -> None:
    for node in terminals:
        if node in highlight_nodes:
            continue
        x_value = x_coords[node]
        y_value = y_coords[node]
        dy = offset_points if y_value >= 0 else -offset_points
        va = "bottom" if y_value >= 0 else "top"
        annotate_point_offset(
            ax=ax,
            x=x_value,
            y=y_value,
            text=leaf_labels[node],
            dx=0,
            dy=dy,
            fontsize=font_size,
            ha="center",
            va=va,
            color=TEXT_COLOR,
            zorder=6,
        )


def plot_tree(
    input_file: Path,
    output_file: Path,
    tick_step: float | None,
    tick_values: str | None,
    count_mode: str,
    decimals: int,
    figure_size: tuple[float, float],
    dpi: int,
    line_width: float,
    tip_spacing: float | None,
    tip_font_size: float,
    label_font_size: float,
    show_tip_labels: bool,
    backbone_length_mode: str,
    hide_backbone_counts: bool,
    side_min_length_ratio: float,
    subtree_min_width_ratio: float,
    subtree_max_width_ratio: float,
    also_pdf: bool,
) -> None:
    _, graph, terminals, _, leaf_labels, edge_weights = build_graph(input_file)
    terminal_a, terminal_b, diameter, path, parent, parent_edge, order = longest_terminal_pair(
        graph, terminals
    )
    children = build_children(parent)
    subtree_counts = compute_subtree_terminal_counts(order, children, terminals)
    subtree_terminal_nodes = compute_subtree_terminal_nodes(order, children, terminals)
    x_on_path, segments = compute_path_positions(path, edge_weights)
    path_set = set(path)
    components = choose_component_sides(path, graph, path_set, x_on_path, subtree_counts)

    positive_edges = [weight for weight in edge_weights.values() if weight > 0]
    min_positive_edge = min(positive_edges) if positive_edges else max(diameter, 1e-6)
    if tip_spacing is None:
        auto_tip_spacing = max(
            diameter / max(math.sqrt(len(terminals)) * 4.0, 30.0),
            min_positive_edge * 0.5,
            diameter / 1000.0 if diameter > 0 else 0.001,
        )
        effective_tip_spacing = auto_tip_spacing
    else:
        effective_tip_spacing = tip_spacing

    min_side_branch_length = max(
        diameter * side_min_length_ratio,
        min_positive_edge * 0.5,
        1e-6,
    )

    x_coords = dict(x_on_path)
    y_coords = {node: 0.0 for node in path}

    for component in components:
        attach = int(component["attach"])
        root = int(component["root"])
        side = int(component["side"])
        local_x, local_y = layout_side_subtree(
            root,
            children,
            parent_edge,
            effective_tip_spacing,
            min_side_branch_length,
        )
        leaf_count = int(component["leaf_count"])
        log_leaf_count = math.log10(leaf_count + 1)
        target_width_ratio = min(
            subtree_max_width_ratio,
            subtree_min_width_ratio + 0.006 * log_leaf_count,
        )
        target_width = max(diameter * target_width_ratio, min_positive_edge * 4.0)
        local_x = compress_centered_x(local_x, target_width)
        attach_x = x_on_path[attach]
        for node, x_value in local_x.items():
            x_coords[node] = attach_x + x_value
            y_coords[node] = side * local_y[node]

    all_x = list(x_coords.values())
    all_y = list(y_coords.values())
    x_span = max(all_x) - min(all_x) if all_x else max(diameter, 1e-6)
    max_abs_y = max((abs(value) for value in all_y), default=0.0)
    axis_scale = max(diameter, max_abs_y, min_positive_edge, 1e-6)

    tick_height = max(axis_scale * 0.01, min_side_branch_length * 0.35)
    tip_offset_points = 8.0
    x_padding = max(axis_scale * 0.03, effective_tip_spacing * 2.0, 1e-6)
    y_padding = max(axis_scale * 0.08, min_side_branch_length * 3.0)
    dense_backbone = len(segments) >= 18
    effective_label_font_size = (
        max(5.0, label_font_size - 1.0) if dense_backbone else label_font_size
    )
    effective_length_font_size = max(effective_label_font_size - 1.0, 5.0)
    backbone_count_rotation = 90 if len(segments) >= 12 else 0
    if backbone_length_mode == "show":
        render_backbone_lengths = True
    elif backbone_length_mode == "hide":
        render_backbone_lengths = False
    else:
        render_backbone_lengths = len(segments) <= 14
    backbone_length_rotation = 90 if render_backbone_lengths and len(segments) >= 10 else 0
    side_line_width = max(line_width * 0.75, 0.5)
    side_alpha = 0.72

    fig, ax = plt.subplots(figsize=figure_size)

    for component in components:
        attach = int(component["attach"])
        root = int(component["root"])
        side = int(component["side"])
        color = UP_COLOR if side > 0 else DOWN_COLOR

        draw_orthogonal_edge(
            ax=ax,
            x_parent=x_coords[attach],
            y_parent=0.0,
            x_child=x_coords[root],
            y_child=y_coords[root],
            color=color,
            line_width=side_line_width,
            alpha=side_alpha,
            zorder=1,
        )

        for node in iter_component_nodes(root, children):
            for child in children.get(node, []):
                draw_orthogonal_edge(
                    ax=ax,
                    x_parent=x_coords[node],
                    y_parent=y_coords[node],
                    x_child=x_coords[child],
                    y_child=y_coords[child],
                    color=color,
                    line_width=side_line_width,
                    alpha=side_alpha,
                    zorder=1,
                )

    segment_infos = []
    for left, right, length in segments:
        ax.plot(
            [x_coords[left], x_coords[right]],
            [0.0, 0.0],
            color=BACKBONE_COLOR,
            lw=line_width * 2.2,
            solid_capstyle="round",
            zorder=3,
        )

        right_count = subtree_counts[right]
        left_count = len(terminals) - right_count
        segment_infos.append(
            {
                "mid_x": (x_coords[left] + x_coords[right]) / 2.0,
                "length": length,
                "left_count": left_count,
                "right_count": right_count,
            }
        )

    label_overlap_tolerance = max(diameter * 0.003, min_positive_edge * 0.5, 1e-6)
    label_rows = assign_overlap_rows(
        [float(segment["mid_x"]) for segment in segment_infos],
        label_overlap_tolerance,
    )

    for row, segment in zip(label_rows, segment_infos):
        mid_x = float(segment["mid_x"])
        left_count = int(segment["left_count"])
        right_count = int(segment["right_count"])
        length = float(segment["length"])

        if not hide_backbone_counts:
            annotate_point_offset(
                ax=ax,
                x=mid_x,
                y=0.0,
                text=format_branch_count(left_count, right_count, count_mode),
                dx=0,
                dy=11 + row * 8,
                fontsize=effective_label_font_size,
                ha="center",
                va="bottom",
                color=TEXT_COLOR,
                bbox=LABEL_BBOX,
                rotation=backbone_count_rotation,
                zorder=6,
            )

        if render_backbone_lengths:
            annotate_point_offset(
                ax=ax,
                x=mid_x,
                y=0.0,
                text=fmt_float(length, decimals),
                dx=0,
                dy=-(10 + row * 7),
                fontsize=effective_length_font_size,
                ha="center",
                va="top",
                color=SUBTEXT_COLOR,
                bbox=LABEL_BBOX,
                rotation=backbone_length_rotation,
                zorder=6,
            )

    ticks = resolve_ticks(diameter, tick_step, tick_values)
    for tick in ticks:
        ax.plot(
            [tick, tick],
            [-tick_height, tick_height],
            color="#111111",
            lw=1.0,
            zorder=4,
        )
        annotate_point_offset(
            ax=ax,
            x=tick,
            y=-tick_height,
            text=fmt_float(tick, decimals),
            dx=0,
            dy=-8,
            fontsize=effective_label_font_size,
            ha="center",
            va="top",
            color=TEXT_COLOR,
            bbox=LABEL_BBOX,
            zorder=6,
        )

    ax.scatter(
        [x_coords[terminal_a], x_coords[terminal_b]],
        [0.0, 0.0],
        s=32,
        color=BACKBONE_COLOR,
        zorder=5,
    )

    annotate_point_offset(
        ax=ax,
        x=x_coords[terminal_a],
        y=0.0,
        text=leaf_labels[terminal_a],
        dx=-4,
        dy=9,
        fontsize=tip_font_size,
        ha="right",
        va="bottom",
        color=BACKBONE_COLOR,
        zorder=6,
    )
    annotate_point_offset(
        ax=ax,
        x=x_coords[terminal_b],
        y=0.0,
        text=leaf_labels[terminal_b],
        dx=4,
        dy=9,
        fontsize=tip_font_size,
        ha="left",
        va="bottom",
        color=BACKBONE_COLOR,
        zorder=6,
    )

    pair_text = (
        f"Longest terminal pair: {leaf_labels[terminal_a]} <-> {leaf_labels[terminal_b]} "
        f"(distance = {fmt_float(diameter, decimals)})"
    )
    ax.text(
        0.5,
        0.985,
        pair_text,
        transform=ax.transAxes,
        fontsize=effective_label_font_size + 1,
        fontweight="bold",
        ha="center",
        va="top",
        color=TEXT_COLOR,
        bbox=LABEL_BBOX,
        zorder=6,
    )

    if count_mode == "split":
        count_note = "Backbone counts = terminal counts on both sides of each backbone edge"
    elif count_mode == "minor":
        count_note = "Backbone counts = smaller-side terminal count of each backbone edge"
    else:
        count_note = "Backbone counts = larger-side terminal count of each backbone edge"

    ax.text(
        0.01,
        0.01,
        count_note,
        transform=ax.transAxes,
        fontsize=max(effective_label_font_size - 1, 5),
        ha="left",
        va="bottom",
        color=SUBTEXT_COLOR,
    )

    if show_tip_labels:
        add_terminal_labels(
            ax=ax,
            terminals=terminals,
            leaf_labels=leaf_labels,
            x_coords=x_coords,
            y_coords=y_coords,
            font_size=tip_font_size,
            offset_points=tip_offset_points,
            highlight_nodes={terminal_a, terminal_b},
        )

    ax.set_xlim(min(all_x) - x_padding, max(all_x) + x_padding)
    ax.set_ylim(min(all_y) - y_padding, max(all_y) + y_padding)
    ax.axis("off")

    output_file.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    saved_outputs: list[Path] = []
    fig.savefig(output_file, dpi=dpi, bbox_inches="tight", pad_inches=0.08)
    saved_outputs.append(output_file)
    if also_pdf and output_file.suffix.lower() != ".pdf":
        pdf_output = derive_pdf_output_path(output_file)
        fig.savefig(pdf_output, bbox_inches="tight", pad_inches=0.08)
        saved_outputs.append(pdf_output)
    plt.close(fig)

    saved_outputs.extend(
        write_backbone_branch_sample_files(
            output_file=output_file,
            segments=segments,
            terminals=terminals,
            leaf_labels=leaf_labels,
            subtree_terminal_nodes=subtree_terminal_nodes,
            x_coords=x_coords,
            terminal_a=terminal_a,
            terminal_b=terminal_b,
            diameter=diameter,
            decimals=decimals,
        )
    )

    print(f"Input tree: {input_file}")
    print(f"Longest pair: {leaf_labels[terminal_a]} <-> {leaf_labels[terminal_b]}")
    print(f"Longest pair distance: {fmt_float(diameter, decimals)}")
    for saved_output in saved_outputs:
        print(f"Output figure: {saved_output}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Draw an unrooted tree by using the longest terminal pair as a horizontal axis."
        )
    )
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="Input Newick file.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("p_dis_2_longest_axis.png"),
        help="Output image file, for example PNG or PDF.",
    )
    parser.add_argument(
        "--tick-step",
        type=float,
        default=None,
        help="Tick interval on the longest-pair axis. Ignored when --tick-values is used.",
    )
    parser.add_argument(
        "--tick-values",
        type=str,
        default=None,
        help="Comma-separated tick positions, for example: 0,0.02,0.04,0.06",
    )
    parser.add_argument(
        "--count-mode",
        choices=["split", "minor", "major"],
        default="split",
        help="How to show terminal counts on each backbone edge.",
    )
    parser.add_argument(
        "--decimals",
        type=int,
        default=4,
        help="Decimal places for distances and tick labels.",
    )
    parser.add_argument(
        "--figsize",
        type=parse_figsize,
        default=(24.0, 9.0),
        help="Figure size as WIDTH,HEIGHT.",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="Output DPI.",
    )
    parser.add_argument(
        "--line-width",
        type=float,
        default=1.2,
        help="Tree line width.",
    )
    parser.add_argument(
        "--tip-spacing",
        type=float,
        default=None,
        help="Horizontal spacing used to separate leaves in side subtrees. Default is auto.",
    )
    parser.add_argument(
        "--tip-font-size",
        type=float,
        default=6.5,
        help="Terminal label font size.",
    )
    parser.add_argument(
        "--label-font-size",
        type=float,
        default=7.0,
        help="Backbone annotation font size.",
    )
    parser.add_argument(
        "--show-tip-labels",
        action="store_true",
        help="Show all terminal labels. By default only the longest-pair terminals are labeled.",
    )
    parser.add_argument(
        "--backbone-length-mode",
        choices=["auto", "show", "hide"],
        default="auto",
        help=(
            "How to show branch length labels on backbone edges. "
            "'auto' hides them for dense backbone paths to keep the figure readable."
        ),
    )
    parser.add_argument(
        "--hide-backbone-counts",
        action="store_true",
        help="Hide the sample count label on each backbone edge.",
    )
    parser.add_argument(
        "--side-min-length-ratio",
        type=float,
        default=0.01,
        help=(
            "Minimum visual height of off-axis edges as a ratio of the longest-pair distance. "
            "Useful when many branch lengths are zero or nearly zero."
        ),
    )
    parser.add_argument(
        "--subtree-min-width-ratio",
        type=float,
        default=0.006,
        help=(
            "Minimum off-axis subtree width as a ratio of the longest-pair distance. "
            "Smaller values keep the backbone more central."
        ),
    )
    parser.add_argument(
        "--subtree-max-width-ratio",
        type=float,
        default=0.025,
        help=(
            "Maximum off-axis subtree width as a ratio of the longest-pair distance. "
            "Useful for preventing large clades from stretching the figure horizontally."
        ),
    )
    parser.add_argument(
        "--also-pdf",
        action="store_true",
        help="Also export a sibling PDF file next to the main output.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    plot_tree(
        input_file=args.input,
        output_file=args.output,
        tick_step=args.tick_step,
        tick_values=args.tick_values,
        count_mode=args.count_mode,
        decimals=args.decimals,
        figure_size=args.figsize,
        dpi=args.dpi,
        line_width=args.line_width,
        tip_spacing=args.tip_spacing,
        tip_font_size=args.tip_font_size,
        label_font_size=args.label_font_size,
        show_tip_labels=args.show_tip_labels,
        backbone_length_mode=args.backbone_length_mode,
        hide_backbone_counts=args.hide_backbone_counts,
        side_min_length_ratio=args.side_min_length_ratio,
        subtree_min_width_ratio=args.subtree_min_width_ratio,
        subtree_max_width_ratio=args.subtree_max_width_ratio,
        also_pdf=args.also_pdf,
    )


if __name__ == "__main__":
    main()
