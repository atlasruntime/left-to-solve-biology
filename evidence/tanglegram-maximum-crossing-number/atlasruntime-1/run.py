"""Certify the crossing number of a 64-leaf tanglegram on an 8-by-8 grid."""

from functools import cache
from itertools import product
import json
from math import comb


SIZE = 8
MACRO = (((0, 1), (2, 3)), ((4, 5), (6, 7)))
LOCAL = (
    (((1, 4), (2, 6)), ((0, 5), (3, 7))),
    (((1, 4), (3, 6)), ((0, 5), (2, 7))),
    (((0, 4), (2, 6)), ((1, 5), (3, 7))),
    (((3, 5), (1, 6)), ((2, 4), (0, 7))),
    (((0, 5), (2, 6)), ((1, 4), (3, 7))),
    (((3, 5), (0, 6)), ((2, 4), (1, 7))),
    (((2, 5), (1, 6)), ((3, 4), (0, 7))),
    (((3, 4), (0, 6)), ((2, 5), (1, 7))),
)


@cache
def leaf_orders(tree):
    if isinstance(tree, int):
        return ((tree,),)
    orders = []
    for left, right in product(*map(leaf_orders, tree)):
        orders.extend((left + right, right + left))
    return tuple(orders)


def inversion_count(order, position):
    return sum(position[a] > position[b]
               for i, a in enumerate(order) for b in order[i + 1:])


def optimal_local_orders():
    best_score = comb(SIZE, 2) * SIZE + 1
    best_macro_order = None
    best_local_orders = None
    all_local_orders = tuple(map(leaf_orders, LOCAL))
    for macro_order in leaf_orders(MACRO):
        position = {label: rank for rank, label in enumerate(macro_order)}
        minima = [min((inversion_count(order, position), order) for order in orders)
                  for orders in all_local_orders]
        score = sum(count for count, _ in minima)
        if score < best_score:
            best_score = score
            best_macro_order = macro_order
            best_local_orders = tuple(order for _, order in minima)
    return best_score, best_macro_order, best_local_orders


@cache
def shapes(leaves):
    if leaves == 1:
        return (None,)
    answer = []
    for left_size in range(1, leaves // 2 + 1):
        right_size = leaves - left_size
        for i, left in enumerate(shapes(left_size)):
            for j, right in enumerate(shapes(right_size)):
                if left_size != right_size or i <= j:
                    answer.append((left, right))
    return tuple(answer)


def label_shape(shape):
    labels = iter(range(SIZE))

    def visit(part):
        if part is None:
            return next(labels)
        return tuple(map(visit, part))

    return visit(shape)


def labels_before(leaf_order):
    prefixes = [0] * SIZE
    seen = 0
    for label in leaf_order:
        prefixes[label] = seen
        seen |= 1 << label
    return tuple(prefixes)


def label_subset(mask):
    return tuple(label for label in range(SIZE) if mask & (1 << label))


def greatest_total_score(macro_tree, subsets):
    """Maximize the sum over macro layouts of one local tree's optimal score."""
    # Reversing the entire macro order preserves every optimized local score.
    left, right = macro_tree
    representatives = tuple(a + b for a, b in product(leaf_orders(left), leaf_orders(right)))
    if len(representatives) != 1 << (SIZE - 2):
        raise ArithmeticError("Unexpected macro layout count")
    prefixes = tuple(map(labels_before, representatives))
    best = [0] * (1 << SIZE)
    for mask in range(1, 1 << SIZE):
        left_mask = (mask - 1) & mask
        while left_mask:
            right_mask = mask ^ left_mask
            if left_mask < right_mask:
                left_labels = subsets[left_mask]
                pairs = len(left_labels) * len(subsets[right_mask])
                split_total = 0
                for orientation in prefixes:
                    inversions = sum((orientation[label] & right_mask).bit_count()
                                     for label in left_labels)
                    split_total += min(inversions, pairs - inversions)
                best[mask] = max(best[mask], best[left_mask] + best[right_mask] + split_total)
            left_mask = (left_mask - 1) & mask
    return best[-1]


def verify_grid_upper_bound():
    subsets = tuple(map(label_subset, range(1 << SIZE)))
    macro_shapes = shapes(SIZE)
    if len(macro_shapes) != 23:
        raise ArithmeticError("Unexpected number of macro tree shapes")
    totals = tuple(greatest_total_score(label_shape(shape), subsets) for shape in macro_shapes)
    macro_layouts = 1 << (SIZE - 2)
    maximum_total = max(totals)
    return SIZE * maximum_total // macro_layouts, (maximum_total, macro_layouts)


def grid_tree(macro, copies, label):
    def relabel(tree, index):
        if isinstance(tree, int):
            return label(index, tree)
        return tuple(relabel(child, index) for child in tree)

    if isinstance(macro, int):
        return relabel(copies[macro], macro)
    return tuple(grid_tree(child, copies, label) for child in macro)


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    return "(" + ",".join(map(newick, tree)) + ")"


def main():
    if len(LOCAL) != SIZE or any(len(leaf_orders(tree)) != 1 << (SIZE - 1) or
                                 sorted(leaf_orders(tree)[0]) != list(range(SIZE))
                                 for tree in LOCAL):
        raise ArithmeticError("Invalid local tree labels")
    local_score, macro_order, local_orders = optimal_local_orders()
    fixed_crossings = comb(SIZE, 2) ** 2
    crossing_number = fixed_crossings + 2 * local_score
    left_order = tuple(SIZE * row + col for row in macro_order for col in local_orders[row])
    right_order = tuple(SIZE * row + col for col in macro_order for row in local_orders[col])
    right_position = {label: index for index, label in enumerate(right_order)}
    if inversion_count(left_order, right_position) != crossing_number:
        raise ArithmeticError("Literal inversion count disagrees with the grid decomposition")
    side_upper_bound, (average_numerator, average_denominator) = verify_grid_upper_bound()
    grid_upper_bound = fixed_crossings + 2 * side_upper_bound
    if crossing_number != grid_upper_bound:
        raise ArithmeticError("The witness does not attain the grid upper bound")

    left = grid_tree(MACRO, LOCAL, lambda row, col: SIZE * row + col)
    right = grid_tree(MACRO, LOCAL, lambda col, row: SIZE * row + col)
    print(json.dumps({
        "leaves": SIZE ** 2,
        "left_newick": newick(left) + ";",
        "right_newick": newick(right) + ";",
        "matching_by_label": list(range(SIZE ** 2)),
        "complete_grid_upper_bound": grid_upper_bound,
        "greatest_average_per_attached_tree": f"{average_numerator}/{average_denominator}",
    }))
    print(json.dumps({"interval": [str(crossing_number), str(crossing_number)]}))


if __name__ == "__main__":
    main()
