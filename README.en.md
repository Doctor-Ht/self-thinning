# Self-thinning and the history of survivors

[中文首页](README.md) · [Main notes in Chinese](papers/scaling-and-survival.pdf) · [Initial models](papers/local-competition.pdf) · [Data and code](simulations/) · [References](literature/evidence.tsv)

> [!WARNING]
> **A note from the repository owner**
>
> **astra6.3** carried out the entire derivation. I don't work in mathematics and haven't verified any of it. This started as a passing question that caught my interest. I'm sharing the notes for curiosity's sake only.
>
> The calculations, proofs and literature comparisons may contain errors. The included simulations and software checks provide no independent validation. This work has not been peer reviewed and makes no claim of priority.

## Why does the exponent depend on competition time?

Imagine stationary points competing for a continuous resource. Each patch supplies its nearest surviving point. When a point dies, its neighbours gain access to future production on its former territory. They inherit none of its past accumulation.

The notes explore a death rate bounded above and below by positive multiples of $r^{-z}$, where $r$ is the nearest living neighbour distance. With constant input per unit area, no births and no decay, the proposed scaling in dimension $d$ is

$$
n(t)\asymp t^{-d/z},\qquad \bar m(t)\asymp n(t)^{-(1+z/d)}.
$$

These are proposed two-sided bounds within a range of scales. In two dimensions $z=1$ gives the familiar exponent $-3/2$, while $z=2$ gives $-2$. Explaining real stands would require measuring the distance dependence of mortality independently.

## Can the same density trajectory hide different histories?

Let $F(t)$ be the share of all past input attributed to labels that remain alive at time $t$. In a voter model, each opinion starts at a different site and earns one unit per supporter per unit time. Filter the opinions at the end, then count all the time ever spent supporting those that remain.

![Historical shares for the voter model, matched independent deaths and a separate fixed-site simulation](figures/history.png)

The green curve represents a one-dimensional voter model. The dashed blue curve uses independent lifetimes chosen to match its entire survival curve. The notes suggest limiting shares of $3/4$ and $2/3$ respectively. The orange series shows a separate finite simulation of fixed sites.

## Recomputing the tables

From the repository root, run **python simulations/check.py** using Python 3.10+ with assertions enabled. This uses only the standard library. It regenerates pooled estimates, multi-window fits and a numerical comparison for the one-dimensional walk. [Further instructions](REPRODUCE.md) cover the optional Node.js simulations and XeLaTeX build.

Corrections, counterexamples and prior references are welcome in [Issues](https://github.com/Doctor-Ht/self-thinning/issues).
