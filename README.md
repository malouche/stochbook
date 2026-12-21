# stochbook 0.3.0

R functions that accompany *Stochastic Processes: A First Course in Discrete
and Continuous Time*. `stochbook` is the package name.

```bash
R CMD build stochbook                  # from the parent folder; builds the vignettes
R CMD INSTALL stochbook_0.3.0.tar.gz
```

```r
library(stochbook)
browseVignettes("stochbook")           # one guide per chapter

dist_at(book_chains$visibility, "R", 2)
set.seed(1); extinct_prob(2000, 1, c(0.25, 0.25, 0.5), 30)
extinction_q(c(0.25, 0.25, 0.5))
```

| Function | Purpose |
|---|---|
| `check_P` | Check a transition matrix |
| `dist_at` | Distribution at times 0 to n |
| `sim_chain` | Simulate a Markov chain |
| `gw_path` | Simulate a Galton-Watson process |
| `extinct_prob` | Simulated extinction by generation n |
| `extinction_q` | Exact probability of eventual extinction |
| `sim_poisson` | Arrival times of a Poisson process |
| `bd_stationary` | Long-run shares of a birth-death chain |
| `bayes_table` | Bayes' rule as a table |
| `balance_equations` | Balance equations and their solution |
| `first_passage_table` | First-passage probabilities by the table method |
| `first_step` | First-step equations for hitting probabilities and mean times |
| `plot_long_run` | Distribution or share of time against n |
| `extinction_ladder` | The ladder q_n and its cobweb plot |
| `sim_renewal` | Arrival times of a renewal process |
| `check_poisson` | Mean, sd, CV and Q-Q plot of gaps |
| `sim_birth_death` | A path of a birth-death chain |
| `book_chains` | Matrices of the book's running examples |

Licence: the code of this package is under the MIT licence (see `LICENSE.md`). The
book it accompanies is not covered: it remains all rights reserved.
