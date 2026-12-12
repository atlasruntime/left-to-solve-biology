# A 64-leaf tanglegram with crossing number 948

The interval gives the exact minimum number of crossings of one explicit 64-leaf tanglegram. It proves $\gamma(64)\ge 948$ and exceeds the pending 944-crossing witness in PR #211. The same computation proves that 948 is the maximum within the family of complete $8\times8$ grid tanglegrams defined below. [Problem and verification contract](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) · [PR #211](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/211)

## Witness and crossing count

Identify each leaf with a cell $(i,j)$ in $\{0,\ldots,7\}^2$. On the left, the eight leaves of a rooted binary tree index the rows, and eight-leaf binary trees attached at its leaves index the columns in each row. On the right, the top tree indexes the columns and its eight attached trees index the rows. The matching sends each cell to itself. The witness uses the same top tree and the same list of eight attached trees on both sides, with row and column indices transposed. The exact trees and matching are printed in the replay.

For every pair of distinct rows and pair of distinct columns, exactly one of the two opposite-corner leaf pairs crosses, regardless of the layouts. This accounts for $\binom{8}{2}^2=784$ crossings. For pairs within one row, the left attached tree and the right top tree determine the relative orders. Once the right top order is fixed, the left attached trees can each minimize their contribution independently. The analogous calculation for pairs within one column uses the left top order and the right attached trees. These two minimizations use disjoint flips, so their minima add.

`run.py` enumerates every macro layout and every layout of each attached tree and counts their inversions directly. The exact minimum for each of the two independent contributions is 82. It then reconstructs both 64-leaf orders and independently counts all inversions, obtaining $784+82+82=948$. The computation uses only standard-library integer arithmetic.

## Optimality for the complete grid family

Fix any top tree $M$ on eight labels. For a given order of its leaves and a given attached tree $T$, the best left/right choice at one split of $T$ affects just the pairs separated there. For the two child sets $A$ and $B$ of that split, let $s$ be the number of inversions from placing $A$ before $B$. The best contribution from that split is $\min(s, |A||B|-s)$. Sum these contributions over the splits to get the best score for the given order.

The sum of this score over all orders of $M$ still decomposes additively over the splits of $T$. A subset dynamic program therefore finds the largest such sum over all attached trees. Singleton subsets have score zero. For every larger label subset, the program tries each unordered nonempty bipartition, adds its split score summed over the orders of $M$, and adds the two previously computed subset maxima. Reversing a top layout preserves every best split score, so exactly half the top layouts suffice for the average.

The program enumerates all 23 unordered rooted binary shapes of $M$ by recursively joining shapes of smaller sizes. Relabeling the top tree simply permutes the set of available attached trees. The greatest individual average over all top and attached trees is $656/64=82/8$. For any eight attached trees, the minimum over layouts of $M$ of their sum is no greater than its average, which is at most 82. This bound applies independently to the rows and columns of the full grid. The witness attains both bounds.

The full rectangular template builds on the 63-leaf construction in PR #233 and the earlier product construction in PR #184. The attached trees were found by optimizing weighted sums of exact layout scores with a subset dynamic program. The verifier checks the resulting trees and the upper bound independently of the search. [PR #233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) · [PR #184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184)
