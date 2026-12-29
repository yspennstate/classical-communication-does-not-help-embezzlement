# Classical communication does not help embezzlement

Yitzchak Shmalo

Two parties who share a suitable entangled state can create a new entangled state from it and return the shared state almost unchanged. We prove that classical communication does not improve the accuracy: for every target state and every n, the best fidelity with a shared state of Schmidt rank at most n is the same for local operations and classical communication as for local unitaries. For a target of finite rank and entropy S the best overlap F satisfies 1 - F = (1 + o(1)) pi^2 S^2/(2 ln^2 n). One sequence of Schmidt coefficients, cut at n, attains this constant for all targets at once. Such a sequence cannot be decreasing: for every decreasing sequence the error is at least (1 - o(1)) S/(2 ln n) for infinitely many n.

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
