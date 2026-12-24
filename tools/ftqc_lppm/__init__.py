"""L-PPM factory tools. Importing this package loads none of its four subpackages.

factories: exact factory compiler and searches (uses `ftqc_magic`, `ftqc_borrowed_id`)
peak:      peak-qubit x duration optimizer (uses `factories`)
msd:       qLDPC and algebraic factory search (uses `factories`)
reference: reference witnesses; standard library only, imports no other `ftqc` package
"""
