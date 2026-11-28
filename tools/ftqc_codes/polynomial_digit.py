"""One prime-field logical digit translated by a cyclic permutation of symbols."""
from functools import lru_cache
from math import isqrt


@lru_cache(maxsize=512)
def _degree(p):
    if (type(p) is not int or p < 3 or p % 2 == 0
            or any(p % q == 0 for q in range(3, isqrt(p)+1, 2))):
        raise ValueError('the polynomial digit needs an odd prime')
    return (p+1)//2


def polynomial_digit(p):
    """Parameters for the fixed monic polynomial digit, with binary site embedding."""
    r = _degree(p)
    return dict(p=p, r=r, symbols=p, logical_dimension=p, symbol_qubits=(p-1).bit_length(),
                d_x=p-r+1, d_z=r, distance=min(p-r+1,r), free_coefficients=r-1,
                field_order='evaluation at t = 0,...,p-1',
                physical_basis='ordinary binary representation of each field symbol')


def physical_shift(p, addend):
    """Move the symbol at t to t+s; its outgoing logical label is x+addend."""
    r = _degree(p)
    if type(addend) is not int:
        raise ValueError('the addend must be an integer')
    return (-addend * pow(r, -1, p)) % p


def verify_translation(p, addend, destinations):
    """Bind an unsigned permutation of complete symbols to the requested logical shift."""
    s = physical_shift(p,addend)
    if (not isinstance(destinations,(tuple,list)) or len(destinations) != p
            or any(type(j) is not int or j != (i+s)%p for i,j in enumerate(destinations))):
        raise ValueError('incorrect source-to-destination polynomial digit translation')
    return True


def evaluation_word(p, x, lower):
    """One equal-positive-amplitude term, with lower coefficients in increasing degree."""
    r = _degree(p)
    if (type(x) is not int or not 0 <= x < p or not isinstance(lower,(list,tuple))
            or len(lower) != r-1 or any(type(u) is not int or not 0 <= u < p for u in lower)):
        raise ValueError('invalid polynomial digit or free coefficients')
    word = []
    for t in range(p):
        value = (t+x)%p
        for a in reversed(lower):
            value = (value*t+a)%p
        word.append(value)
    return tuple(word)


def correctable(p, hidden, erased):
    """Guarantee for arbitrary hidden bad symbols and decoder-flagged erased symbols."""
    r = _degree(p)
    if (type(hidden) is not int or type(erased) is not int or hidden < 0 or erased < 0
            or hidden+erased > p):
        raise ValueError('invalid numbers of erroneous and erased symbols')
    return 2*hidden+erased < min(p-r+1,r)
