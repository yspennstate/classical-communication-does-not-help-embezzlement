# Classical communication does not help embezzlement

PDF: [main.pdf](main.pdf)

Yitzchak Shmalo

Two parties who share a suitable entangled state can create a new entangled state from it and return the shared state almost unchanged. We prove that classical communication does not improve the accuracy: for every target state and every n, the best fidelity with a shared state of Schmidt rank at most n is the same for local operations and classical communication as for local unitaries. For a target of finite rank and entropy S the best error 1 - F is pi^2 S^2/(2 ln^2 n) to leading order, and every decreasing sequence has error at least (1 - o(1)) S/(2 ln n) for infinitely many n; both facts are due to Y. Wang. One sequence, which is not decreasing, cut at n attains Wang's constant for all targets at once.

## Prior work

Yian Wang, Shared entanglement in quantum networks, Zenodo, 21 December 2026, https://doi.org/10.5281/zenodo.25471464 (Theorems 120 and 122), has the leading term of the error with and without communication, the bound for decreasing sequences, and the equality of the two best fidelities for maximally entangled targets.

## Files

- `main.tex`, `main.pdf`: the paper; `figs/` holds the figures.
- `locc_equals_lu.py`: for random targets and small n, the best overlap without communication against a direct search over shared states for the best fidelity with communication.
- `all_orders.py`, `local_maxima.py`: the best overlap for a target of rank two by going through every order of the products, and the orders that satisfy the equations of the lemma on local maxima.
- `best_not_unique.py`, `two_best_states.py`, `best_states_convert.py`: the examples in the paper of best states that are not unique, and how a best state with communication turns into one without it.
- `table_sequence.py`: errors of the fixed sequence for the second table.
- `figs.py`: the data and TikZ code for the figures.

## Running

Python 3 with NumPy. `figs.py` draws the figures from the logs, which are the saved output of the programs:

    python locc_equals_lu.py > locc_equals_lu.log
    python all_orders.py > all_orders.log
    python local_maxima.py > local_maxima.log
    python best_states_convert.py > best_states_convert.log
    python table_sequence.py 9 15 21 > table_sequence.log
    python figs.py

Random seeds are fixed in the programs.
