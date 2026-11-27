# Bitwise operations

10 built-in function(s) in this category.

- [`BitAnd`](BitAnd.md) — BitAnd[n1, n2, ...] gives the bitwise AND of the integers ni: the integer whose binary representation has ones at positions where all of the ni have ones.  _(Stable)_
- [`BitClear`](BitClear.md) — BitClear[n, k] sets to 0 the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right.  _(Stable)_
- [`BitGet`](BitGet.md) — BitGet[n, k] gets the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right, as 0 or 1.  _(Stable)_
- [`BitLength`](BitLength.md) — BitLength[n] gives the number of binary bits needed to represent the integer n.  _(Stable)_
- [`BitNot`](BitNot.md) — BitNot[n] gives the bitwise NOT of the integer n: ones become zeros and vice versa.  _(Stable)_
- [`BitOr`](BitOr.md) — BitOr[n1, n2, ...] gives the bitwise OR of the integers ni: the integer whose binary representation has ones at positions where any of the ni have ones.  _(Stable)_
- [`BitSet`](BitSet.md) — BitSet[n, k] sets to 1 the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right.  _(Stable)_
- [`BitShiftLeft`](BitShiftLeft.md) — BitShiftLeft[n, k] shifts the binary bits in the integer n to the left by k places, padding with zeros on the right.  _(Stable)_
- [`BitShiftRight`](BitShiftRight.md) — BitShiftRight[n, k] shifts the binary bits in the integer n to the right by k places, dropping bits shifted past the units position.  _(Stable)_
- [`BitXor`](BitXor.md) — BitXor[n1, n2, ...] gives the bitwise XOR of the integers ni: the integer whose binary representation has ones at positions where an odd number of the ni have ones.  _(Stable)_
