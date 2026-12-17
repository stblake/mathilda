(* benchmarks/276-lazy-hermite/corpus.m -- curves whose integral basis is
   costly, with an integrand whose integral is purely algebraic and whose pole
   (x = 7) is a smooth point: the case where a lazy Hermite reduction
   (Bronstein 1998) never needs the integral basis.  {name, family, F}. *)
lazyCorpus = {
 (* S: singular points of degree k over Q (cusps, tacnodes, higher) *)
 {"S1-cusp-k4",   "S", y^4 + (x^4 - 3)^2 y + (x^4 - 3)^3},
 {"S2-cusp-k6",   "S", y^4 + (x^6 - 3)^2 y + (x^6 - 3)^3},
 {"S3-cusp-k8",   "S", y^4 + (x^8 - 3)^2 y + (x^8 - 3)^3},
 {"S4-cusp-k12",  "S", y^4 + (x^12 - 3)^2 y + (x^12 - 3)^3},
 {"S5-tac-k6",    "S", y^4 - 2 (x^6 - 2) y^2 + (x^6 - 2)^2 - (x^6 - 2)^3 x},
 {"S6-tac-k10",   "S", y^4 - 2 (x^10 - 2) y^2 + (x^10 - 2)^2 - (x^10 - 2)^3 x},
 {"S7-y5-k6",     "S", y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4},
 {"S8-y6-k6",     "S", y^6 + (x^6 + x + 1)^4 y + (x^6 + x + 1)^5},
 (* K: constants in the curve *)
 {"K1-sqrt2-k6",  "K", y^4 + (x^6 - 3)^2 y + Sqrt[2] (x^6 - 3)^3},
 {"K2-cbrt2-tac", "K", y^4 - 2 (x^4 - 2^(1/3)) y^2 + (x^4 - 2^(1/3))^2 - (x^4 - 2^(1/3))^3 x},
 {"K3-cbrt2-k6",  "K", y^4 + (x^6 - 2^(1/3))^2 y + (x^6 - 2^(1/3))^3},
 {"K4-s2s3-k4",   "K", y^4 + (x^4 - Sqrt[2] - Sqrt[3])^2 y + (x^4 - Sqrt[2] - Sqrt[3])^3},
 {"K5-nested-k4", "K", y^4 + (x^4 - Sqrt[1 + Sqrt[2]])^2 y + (x^4 - Sqrt[1 + Sqrt[2]])^3},
 {"K6-i-k6",      "K", y^4 + (x^6 - I)^2 y + (x^6 - I)^3},
 {"K7-cbrt2-y5",  "K", y^5 + (x^4 - 2^(1/3))^3 y + (x^4 - 2^(1/3))^4},
 {"K8-root-k4",   "K", y^4 + (x^4 - Root[#^3 - # - 1 &, 1])^2 y + (x^4 - Root[#^3 - # - 1 &, 1])^3},
 (* P: parameters *)
 {"P1-a-k6",      "P", y^4 + a (x^6 - 3)^2 y + (x^6 - 3)^3},
 {"P2-ab",        "P", y^3 + a (x^2 - b)^2 y + (x^2 - b)^4 + x},
 {"P3-a-tac",     "P", y^4 - 2 (x^4 - a) y^2 + (x^4 - a)^2 - (x^4 - a)^3 x},
 {"P4-a-k4-y5",   "P", y^5 + (x^4 - a)^3 y + (x^4 - a)^4},
 {"P5-ab-k6",     "P", y^4 + a (x^6 - b)^2 y + (x^6 - b)^3},
 (* D: high degree in y, deep singularities *)
 {"D1-y8",        "D", y^8 + (x^3 - 2)^5 y + (x^3 - 2)^7},
 {"D2-y8-k6",     "D", y^8 + (x^6 + x + 1)^5 y + (x^6 + x + 1)^7},
 {"D3-y7",        "D", y^7 + (x^4 + x + 1)^4 y^2 + (x^4 + x + 1)^6},
 {"D4-y9",        "D", y^9 + (x^3 + x + 1)^5 y + (x^3 + x + 1)^8},
 {"D5-y6-deep",   "D", y^6 + (x^4 - 2)^7 y + (x^4 - 2)^9},
 (* M: many distinct singular points *)
 {"M1-3fac",      "M", y^4 + ((x^2 - 2) (x^3 - 3) (x^4 - 5))^2 y + ((x^2 - 2) (x^3 - 3) (x^4 - 5))^3},
 {"M2-4fac",      "M", y^4 + ((x^2 + 1) (x^3 - 2) (x^4 + x + 1) (x^5 - 7))^2 y + ((x^2 + 1) (x^3 - 2) (x^4 + x + 1) (x^5 - 7))^3},
 {"M3-mixed",     "M", y^5 + (x^3 - 2)^3 (x^4 + 1)^2 y + (x^3 - 2)^4 (x^4 + 1)^3},
 {"M4-y6-2fac",   "M", y^6 + ((x^4 - 2) (x^5 + x + 1))^4 y + ((x^4 - 2) (x^5 + x + 1))^5},
 {"M5-K-3fac",    "M", y^4 + ((x^2 - Sqrt[2]) (x^3 - 3) (x^4 - 5))^2 y + Sqrt[2] ((x^2 - Sqrt[2]) (x^3 - 3) (x^4 - 5))^3},
 {"M6-tac-2fac",  "M", y^4 - 2 ((x^3 - 2) (x^4 + 1)) y^2 + ((x^3 - 2) (x^4 + 1))^2 - ((x^3 - 2) (x^4 + 1))^3 x}
};
(* X: the regime where the basis dominates (parameters), pushed *)
lazyCorpusX = {
 {"X1-a-tac-k8",    "X", y^4 - 2 (x^8 - a) y^2 + (x^8 - a)^2 - (x^8 - a)^3 x},
 {"X2-a-y5-k6",     "X", y^5 + (x^6 - a)^3 y + (x^6 - a)^4},
 {"X3-ab-tac-k6",   "X", y^4 - 2 (x^6 - a) y^2 + (x^6 - a)^2 - (x^6 - a)^3 (x + b)},
 {"X4-a-y6-k4",     "X", y^6 + (x^4 - a)^4 y + (x^4 - a)^5},
 {"X5-a-sqrt2-tac", "X", y^4 - 2 (x^4 - a Sqrt[2]) y^2 + (x^4 - a Sqrt[2])^2 - (x^4 - a Sqrt[2])^3 x},
 {"X6-abc-k4",      "X", y^4 + a (x^4 - b)^2 y + c (x^4 - b)^3},
 {"X7-a-y7-k4",     "X", y^7 + (x^4 - a)^4 y^2 + (x^4 - a)^6},
 {"X8-a-tac-k12",   "X", y^4 - 2 (x^12 - a) y^2 + (x^12 - a)^2 - (x^12 - a)^3 x},
 {"X9-a-tac-k16",   "X", y^4 - 2 (x^16 - a) y^2 + (x^16 - a)^2 - (x^16 - a)^3 x},
 {"X10-a-tac-k20",  "X", y^4 - 2 (x^20 - a) y^2 + (x^20 - a)^2 - (x^20 - a)^3 x},
 {"X11-a-y8-k4",    "X", y^8 + (x^4 - a)^5 y^2 + (x^4 - a)^7},
 {"X12-a-y9-k4",    "X", y^9 + (x^4 - a)^5 y^2 + (x^4 - a)^8}
};
