/*
 * sym_names.h
 *
 * Cached, interned pointers for well-known symbol names. After
 * sym_names_init() runs, every `SYM_*` is the canonical pointer that
 * `expr_new_symbol("Foo")` and `intern_symbol("Foo")` return for that
 * name. This lets hot evaluator paths replace
 *
 *     strcmp(head->data.symbol.name, "List") == 0
 *
 * with the much cheaper
 *
 *     head->data.symbol.name == SYM_List
 *
 * Every name compared via strcmp on a symbol field anywhere in src/
 * lives here; ad-hoc pointer comparisons elsewhere remain possible by
 * calling intern_symbol() directly.
 */

#ifndef SYM_NAMES_H
#define SYM_NAMES_H

#ifdef __cplusplus
extern "C" {
#endif

extern const char* SYM_Abort;
extern const char* SYM_Abs;
extern const char* SYM_AbsRules;
extern const char* SYM_AbsoluteTime;
extern const char* SYM_AbsoluteTiming;
extern const char* SYM_Accumulate;
extern const char* SYM_Cycles;
extern const char* SYM_PermutationGroup;
extern const char* SYM_AccuracyGoal;
extern const char* SYM_AlgebraicIntegerQ;
extern const char* SYM_AlgebraicNumber;
extern const char* SYM_AlgebraicNumberPolynomial;
extern const char* SYM_AlgebraicNumberDenominator;
extern const char* SYM_AlgebraicNumberNorm;
extern const char* SYM_AlgebraicNumberTrace;
extern const char* SYM_Algebraics;
extern const char* SYM_NumberFieldIntegralBasis;
extern const char* SYM_All;
extern const char* SYM_Alternatives;
extern const char* SYM_And;
extern const char* SYM_Apart;
extern const char* SYM_ArcCos;
extern const char* SYM_ArcCosh;
extern const char* SYM_ArcCot;
extern const char* SYM_ArcCoth;
extern const char* SYM_ArcCsc;
extern const char* SYM_ArcCsch;
extern const char* SYM_ArcSec;
extern const char* SYM_ArcSech;
extern const char* SYM_ArcSin;
extern const char* SYM_ArcSinh;
extern const char* SYM_ArcTan;
extern const char* SYM_ArcTanh;
extern const char* SYM_Arg;
extern const char* SYM_Arnoldi;
extern const char* SYM_Array;
extern const char* SYM_ArrayFlatten;
extern const char* SYM_ArrayReshape;
extern const char* SYM_ArrayPad;
extern const char* SYM_AssumptionRules;
extern const char* SYM_Assumptions;
extern const char* SYM_Automatic;
extern const char* SYM_Banded;
extern const char* SYM_Base;
extern const char* SYM_BasisSize;
extern const char* SYM_BlakeRationalBaseDescent;
extern const char* SYM_Blank;
extern const char* SYM_BlankNullSequence;
extern const char* SYM_BlankSequence;
extern const char* SYM_Block;
extern const char* SYM_Boole;
extern const char* SYM_Boolean;
extern const char* SYM_Booleans;
extern const char* SYM_Break;
extern const char* SYM_Buchberger;
extern const char* SYM_CFRAC;
extern const char* SYM_Catalan;
extern const char* SYM_Ceiling;
extern const char* SYM_ChebyshevT;
extern const char* SYM_ChebyshevU;
extern const char* SYM_ChineseRemainder;
extern const char* SYM_Chop;
extern const char* SYM_ClearAll;
extern const char* SYM_Clip;
extern const char* SYM_CoefficientDomain;
extern const char* SYM_CoefficientRules;
extern const char* SYM_CollectPerVariable;
extern const char* SYM_Commonest;
extern const char* SYM_CompensatedSummation;
extern const char* SYM_Complement;
extern const char* SYM_Complex;
extern const char* SYM_ComplexExpand;
extern const char* SYM_ComplexInfinity;
extern const char* SYM_Complexes;
extern const char* SYM_Composites;
extern const char* SYM_Composition;
extern const char* SYM_RightComposition;
extern const char* SYM_StringTemplate;
extern const char* SYM_TemplateObject;
extern const char* SYM_BaseForm;
extern const char* SYM_CompoundExpression;
extern const char* SYM_MessageName;
extern const char* SYM_Condition;
extern const char* SYM_ConditionalExpression;
extern const char* SYM_Conjugate;
extern const char* SYM_ConjugateTranspose;
extern const char* SYM_ConstantArray;
extern const char* SYM_Continue;
extern const char* SYM_ContinuedFraction;
extern const char* SYM_Convergents;
extern const char* SYM_ContourPoints;
extern const char* SYM_CoprimeQ;
extern const char* SYM_Cos;
extern const char* SYM_Cosh;
extern const char* SYM_Cot;
extern const char* SYM_Coth;
extern const char* SYM_Csc;
extern const char* SYM_Csch;
extern const char* SYM_Cubics;
extern const char* SYM_DampingFactor;
extern const char* SYM_DataType;
extern const char* SYM_DateList;
extern const char* SYM_DistanceFunction;
extern const char* SYM_CriterionFunction;
extern const char* SYM_PerformanceGoal;
extern const char* SYM_Degree;
extern const char* SYM_DesignMatrix;
extern const char* SYM_DegreeLexicographic;
extern const char* SYM_DegreeReverseLexicographic;
extern const char* SYM_DeleteCases;
extern const char* SYM_DeleteDuplicates;
extern const char* SYM_Derivative;
extern const char* SYM_DSolve;
extern const char* SYM_RSolve;
extern const char* SYM_RSolveValue;
extern const char* SYM_DiagonalMatrixQ;
extern const char* SYM_Differences;
extern const char* SYM_Direct;
extern const char* SYM_DirectedInfinity;
extern const char* SYM_Direction;
extern const char* SYM_DiscreteDelta;
extern const char* SYM_Divide;
extern const char* SYM_Divisible;
extern const char* SYM_Divisors;
extern const char* SYM_DivisorSigma;
extern const char* SYM_Dixon;
extern const char* SYM_Do;
extern const char* SYM_DollarFlatRestDollar;   /* "$FlatRest$": match.c Flat leftover catcher */
extern const char* SYM_DollarMachineEpsilon;
extern const char* SYM_DollarMachinePrecision;
extern const char* SYM_DollarMaxMachineNumber;
extern const char* SYM_DollarMaxNumber;
extern const char* SYM_DollarMinMachineNumber;
extern const char* SYM_DollarMinNumber;
extern const char* SYM_Drop;
extern const char* SYM_AiryAi;
extern const char* SYM_AiryAiPrime;
extern const char* SYM_BesselJ;
extern const char* SYM_BesselK;
extern const char* SYM_BesselI;
extern const char* SYM_BesselY;
extern const char* SYM_HankelH1;
extern const char* SYM_HankelH2;
extern const char* SYM_SphericalBesselJ;
extern const char* SYM_SphericalBesselY;
extern const char* SYM_SphericalHankelH1;
extern const char* SYM_SphericalHankelH2;
extern const char* SYM_E;
extern const char* SYM_CharacteristicPolynomial;
extern const char* SYM_Eigenvalues;
extern const char* SYM_EllipticE;
extern const char* SYM_EllipticF;
extern const char* SYM_EllipticK;
extern const char* SYM_EllipticPi;
extern const char* SYM_Erf;
extern const char* SYM_Erfc;
extern const char* SYM_Erfi;
extern const char* SYM_ExpIntegralEi;
extern const char* SYM_ExpIntegralE;
extern const char* SYM_StruveH;
extern const char* SYM_StruveL;
extern const char* SYM_AngerJ;
extern const char* SYM_WeberE;
extern const char* SYM_KelvinBer;
extern const char* SYM_KelvinBei;
extern const char* SYM_KelvinKer;
extern const char* SYM_KelvinKei;
extern const char* SYM_LogIntegral;
extern const char* SYM_RiemannR;
extern const char* SYM_CubeRoot;
extern const char* SYM_Cyclotomic;
extern const char* SYM_Surd;
extern const char* SYM_SawtoothWave;
extern const char* SYM_SquareWave;
extern const char* SYM_TriangleWave;
extern const char* SYM_SinIntegral;
extern const char* SYM_CosIntegral;
extern const char* SYM_SinhIntegral;
extern const char* SYM_CoshIntegral;
extern const char* SYM_FresnelC;
extern const char* SYM_FresnelS;
extern const char* SYM_Sinc;
extern const char* SYM_InverseErf;
extern const char* SYM_InverseErfc;
extern const char* SYM_Eigenvectors;
extern const char* SYM_ECM;
extern const char* SYM_Element;
extern const char* SYM_Eliminate;
extern const char* SYM_EliminationOrder;
extern const char* SYM_Equal;
extern const char* SYM_EulerGamma;
extern const char* SYM_EulerSum;
extern const char* SYM_Evaluate;
extern const char* SYM_EvaluationMonitor;
extern const char* SYM_Except;
extern const char* SYM_Exclusions;
extern const char* SYM_BoundaryStyle;
extern const char* SYM_ExclusionStyle;
extern const char* SYM_Exp;
extern const char* SYM_ExtendedGCD;
extern const char* SYM_Extension;
extern const char* SYM_FEAST;
extern const char* SYM_Factor;
extern const char* SYM_FactorList;
extern const char* SYM_Fit;
extern const char* SYM_FindFit;
extern const char* SYM_FitRegularization;
extern const char* SYM_FactorSquareFree;
extern const char* SYM_FactorSquareFreeList;
extern const char* SYM_FactorTerms;
extern const char* SYM_False;
extern const char* SYM_Fourier;
extern const char* SYM_InverseFourier;
extern const char* SYM_FourierParameters;
extern const char* SYM_FourierDCT;
extern const char* SYM_FourierDST;
extern const char* SYM_ListConvolve;
extern const char* SYM_ListCorrelate;
extern const char* SYM_ListGradient;
extern const char* SYM_FileBaseName;
extern const char* SYM_FileExistsQ;
extern const char* SYM_FileExtension;
extern const char* SYM_FileNameJoin;
extern const char* SYM_FileNameSplit;
extern const char* SYM_FilePrint;
extern const char* SYM_FileSize;
extern const char* SYM_Fermat;
extern const char* SYM_Fibonacci;
extern const char* SYM_LucasL;
extern const char* SYM_LegendreP;
extern const char* SYM_LegendreQ;
extern const char* SYM_LaguerreL;
extern const char* SYM_JacobiP;
extern const char* SYM_RiemannSiegelZ;
extern const char* SYM_RiemannSiegelTheta;
extern const char* SYM_FindIntegerNullVector;
extern const char* SYM_FindMaximum;
extern const char* SYM_FindMinimum;
extern const char* SYM_FindRoot;
extern const char* SYM_FirstPosition;
extern const char* SYM_Flat;
extern const char* SYM_Flatten;
extern const char* SYM_FlattenAt;
extern const char* SYM_Floor;
extern const char* SYM_For;
extern const char* SYM_ForAll;
extern const char* SYM_FractionalPart;
extern const char* SYM_Frobenius;
extern const char* SYM_FromAbove;
extern const char* SYM_FromBelow;
extern const char* SYM_FromCoefficientRules;
extern const char* SYM_FromContinuedFraction;
extern const char* SYM_FromDigits;
extern const char* SYM_Full;
extern const char* SYM_FullForm;
extern const char* SYM_Function;
extern const char* SYM_Beta;
extern const char* SYM_Gamma;
extern const char* SYM_Binomial;
extern const char* SYM_Multinomial;
extern const char* SYM_BarnesG;
extern const char* SYM_GammaRegularized;
extern const char* SYM_BetaRegularized;
extern const char* SYM_InverseGammaRegularized;
extern const char* SYM_InverseBetaRegularized;
extern const char* SYM_Hyperfactorial;
extern const char* SYM_Subfactorial;
extern const char* SYM_Gudermannian;
extern const char* SYM_InverseGudermannian;
extern const char* SYM_Haversine;
extern const char* SYM_InverseHaversine;
extern const char* SYM_DawsonF;
extern const char* SYM_QPochhammer;
extern const char* SYM_AiryBi;
extern const char* SYM_AiryBiPrime;
extern const char* SYM_InterpolatingFunction;
extern const char* SYM_PredictorFunction;
extern const char* SYM_FittedModel;
extern const char* SYM_LearnedDistribution;
extern const char* SYM_ClassifierFunction;
extern const char* SYM_DimensionReducerFunction;
extern const char* SYM_Interpolation;
extern const char* SYM_ListInterpolation;
extern const char* SYM_InterpolationOrder;
extern const char* SYM_InterpolationPoints;
extern const char* SYM_InterpolationPrecision;
extern const char* SYM_PeriodicInterpolation;
extern const char* SYM_GaussianIntegers;
extern const char* SYM_GeneratedParameters;
extern const char* SYM_Glaisher;
extern const char* SYM_GoldenAngle;
extern const char* SYM_GoldenRatio;
extern const char* SYM_Gradient;
extern const char* SYM_Grad;
extern const char* SYM_Div;
extern const char* SYM_Curl;
extern const char* SYM_Laplacian;
extern const char* SYM_Greater;
extern const char* SYM_GreaterEqual;
extern const char* SYM_GroebnerBasis;
extern const char* SYM_GroebnerWalk;
extern const char* SYM_HankelMatrix;
extern const char* SYM_HarmonicNumber;
extern const char* SYM_Hash;
extern const char* SYM_Heads;
extern const char* SYM_HermiteH;
extern const char* SYM_Hypergeometric0F1;
extern const char* SYM_Hypergeometric1F1;
extern const char* SYM_Hypergeometric2F1;
extern const char* SYM_HypergeometricPFQ;
extern const char* SYM_HypergeometricPFQRegularized;
extern const char* SYM_Hypergeometric0F1Regularized;
extern const char* SYM_Hypergeometric1F1Regularized;
extern const char* SYM_Hypergeometric2F1Regularized;
extern const char* SYM_MeijerG;
extern const char* SYM_FunctionExpand;
extern const char* SYM_HypergeometricU;
extern const char* SYM_WhittakerM;
extern const char* SYM_MathieuC;
extern const char* SYM_MathieuCPrime;
extern const char* SYM_MathieuS;
extern const char* SYM_MathieuSPrime;
extern const char* SYM_WhittakerW;
extern const char* SYM_ParabolicCylinderD;
extern const char* SYM_GegenbauerC;
extern const char* SYM_HeavisideTheta;
extern const char* SYM_HermitianMatrixQ;
extern const char* SYM_Hessian;
extern const char* SYM_HilbertMatrix;
extern const char* SYM_Hold;
extern const char* SYM_HoldAll;
extern const char* SYM_HoldAllComplete;
extern const char* SYM_HoldComplete;
extern const char* SYM_HoldFirst;
extern const char* SYM_HoldForm;
extern const char* SYM_HoldPattern;
extern const char* SYM_Literal;
/* Literal is the obsolete System` synonym of HoldPattern: a distinct symbol
 * (it prints as Literal and ReleaseHold leaves it alone) that every pattern
 * consumer -- the matcher, rule storage, ReplaceAll, Cases -- reads exactly as
 * HoldPattern. Test pattern semantics with this predicate, never with a bare
 * == SYM_HoldPattern. */
#define SYM_IS_HOLDPATTERN(h) ((h) == SYM_HoldPattern || (h) == SYM_Literal)
extern const char* SYM_KeyValuePattern;
extern const char* SYM_HoldRest;
extern const char* SYM_I;
extern const char* SYM_Identity;
extern const char* SYM_If;
extern const char* SYM_Im;
extern const char* SYM_Implies;
extern const char* SYM_Equivalent;
extern const char* SYM_Indeterminate;
extern const char* SYM_InexactNumbers;
extern const char* SYM_Inequality;
extern const char* SYM_Infinity;
extern const char* SYM_Inner;
extern const char* SYM_InputForm;
extern const char* SYM_CharacterRange;
extern const char* SYM_WordBoundary;
extern const char* SYM_EndOfLine;
extern const char* SYM_StartOfLine;
extern const char* SYM_PunctuationCharacter;
extern const char* SYM_HexadecimalCharacter;
extern const char* SYM_OutputForm;
extern const char* SYM_StringForm;
extern const char* SYM_Integer;
extern const char* SYM_IntegerDigits;
extern const char* SYM_IntegerLength;
extern const char* SYM_BitLength;
extern const char* SYM_BitXor;
extern const char* SYM_BitAnd;
extern const char* SYM_BitOr;
extern const char* SYM_BitNot;
extern const char* SYM_BitSet;
extern const char* SYM_BitClear;
extern const char* SYM_BitGet;
extern const char* SYM_BitShiftLeft;
extern const char* SYM_BitShiftRight;
extern const char* SYM_IntegerExponent;
extern const char* SYM_DigitCount;
extern const char* SYM_DigitSum;
extern const char* SYM_IntegerString;
extern const char* SYM_IntegerPart;
extern const char* SYM_IntegerPartitions;
extern const char* SYM_Integers;
extern const char* SYM_Inactive;
extern const char* SYM_Activate;
extern const char* SYM_Integrate;
extern const char* SYM_LaplaceTransform;
extern const char* SYM_Intersection;
extern const char* SYM_Interval;
extern const char* SYM_Inverse;
extern const char* SYM_InverseFunction;
extern const char* SYM_InverseFunctions;
extern const char* SYM_IrreduciblePolynomialQ;
extern const char* SYM_Jacobian;
extern const char* SYM_JacobiSymbol;
extern const char* SYM_KroneckerSymbol;
extern const char* SYM_ByteArray;
extern const char* SYM_BinarySerialize;
extern const char* SYM_BinaryDeserialize;
extern const char* SYM_DumpSave;
extern const char* SYM_CompressionMethod;
extern const char* SYM_CompressionLevel;
extern const char* SYM_ModularInverse;
extern const char* SYM_Join;
extern const char* SYM_Khinchin;
extern const char* SYM_KroneckerDelta;
extern const char* SYM_Less;
extern const char* SYM_LeastSquares;
extern const char* SYM_LessEqual;
extern const char* SYM_Limit;
extern const char* SYM_Level;
extern const char* SYM_Levin;
extern const char* SYM_Lexicographic;
extern const char* SYM_LatticeReduce;
extern const char* SYM_LinearSolve;
extern const char* SYM_LiouvilleLambda;
extern const char* SYM_MangoldtLambda;
extern const char* SYM_PrimeOmega;
extern const char* SYM_PrimeNu;
extern const char* SYM_PrimePi;
extern const char* SYM_PrimePowerQ;
extern const char* SYM_List;
extern const char* SYM_Listable;
extern const char* SYM_ListQ;
/* NDArray (dense machine-precision ndarray) data-structure family, and the
 * packed-List surface over the same storage (see pack.h). */
extern const char* SYM_NDArray;
extern const char* SYM_PackedArrayQ;
extern const char* SYM_ToNDArray;
extern const char* SYM_FromNDArray;
/* Association (Wolfram-Language <| ... |>) data-structure family. */
extern const char* SYM_Association;
extern const char* SYM_AssociationQ;
extern const char* SYM_Keys;
extern const char* SYM_Values;
extern const char* SYM_Key;
extern const char* SYM_Lookup;
extern const char* SYM_KeyExistsQ;
extern const char* SYM_KeyDrop;
extern const char* SYM_KeyTake;
extern const char* SYM_KeyUnion;
/* assoc_ops.c: Splice construct and JoinAcross option values */
extern const char* SYM_Splice;
extern const char* SYM_KeyCollisionFunction;
extern const char* SYM_Left;
extern const char* SYM_Right;
extern const char* SYM_KeyValueMap;
extern const char* SYM_AssociateTo;
extern const char* SYM_Merge;
extern const char* SYM_AssociationThread;
extern const char* SYM_Counts;
extern const char* SYM_CountsBy;
extern const char* SYM_GroupBy;
extern const char* SYM_InitializationValue;
extern const char* SYM_Missing;
extern const char* SYM_MixedRadix;
extern const char* SYM_LinearSolveFunction;
extern const char* SYM_MatchQ;
extern const char* SYM_KeySort;
extern const char* SYM_KeySortBy;
extern const char* SYM_KeyMap;
extern const char* SYM_KeySelect;
extern const char* SYM_PositionIndex;
extern const char* SYM_AssociationMap;
extern const char* SYM_LUDecomposition;
extern const char* SYM_Log;
extern const char* SYM_LogGamma;
extern const char* SYM_LogicalExpand;
extern const char* SYM_Log1p;
extern const char* SYM_Log10;
extern const char* SYM_Log2;
extern const char* SYM_SparseArray;
extern const char* SYM_LinkedList;
extern const char* SYM_PVector;
extern const char* SYM_Insert;
extern const char* SYM_Delete;
extern const char* SYM_ReplacePart;
extern const char* SYM_PVectorQ;
extern const char* SYM_Push;
extern const char* SYM_Pop;
extern const char* SYM_PopFirst;
extern const char* SYM_CompiledFunction;
extern const char* SYM_Band;
extern const char* SYM_ArrayRules;
extern const char* SYM_ArrayQ;
extern const char* SYM_ArrayDepth;
extern const char* SYM_LogExpRules;
extern const char* SYM_Longest;
extern const char* SYM_MachineEpsilon;
extern const char* SYM_MachineNumberQ;
extern const char* SYM_MachinePrecision;
extern const char* SYM_SetPrecision;
extern const char* SYM_Quantile;
extern const char* SYM_SetAccuracy;
extern const char* SYM_MantissaExponent;
extern const char* SYM_Max;
extern const char* SYM_MaximalBy;
extern const char* SYM_Maximize;
extern const char* SYM_MinimalBy;
extern const char* SYM_MaxIterations;
extern const char* SYM_MaxPoints;
extern const char* SYM_MaxRecursion;
extern const char* SYM_MaxRoots;
extern const char* SYM_JordanDecomposition;
extern const char* SYM_MatrixExp;
extern const char* SYM_MatrixFunction;
extern const char* SYM_MatrixLog;
extern const char* SYM_MatrixPower;
extern const char* SYM_MatrixQ;
extern const char* SYM_MatrixRank;
extern const char* SYM_Method;
extern const char* SYM_Min;
extern const char* SYM_Minimize;
extern const char* SYM_MinimalPolynomial;
extern const char* SYM_MinRecursion;
extern const char* SYM_Mod;
extern const char* SYM_Module;
extern const char* SYM_Modulus;
extern const char* SYM_MoebiusMu;
extern const char* SYM_MonomialList;
extern const char* SYM_MonomialOrder;
extern const char* SYM_MultiplicativeOrder;
extern const char* SYM_ND;
extern const char* SYM_NHoldAll;
extern const char* SYM_NHoldFirst;
extern const char* SYM_NHoldRest;
extern const char* SYM_NIntegrate;
extern const char* SYM_NLimit;
extern const char* SYM_NMaximize;
extern const char* SYM_NMinimize;
extern const char* SYM_NResidue;
extern const char* SYM_Residue;
extern const char* SYM_NRoots;
extern const char* SYM_NSolve;
extern const char* SYM_NSeries;
extern const char* SYM_NSum;
extern const char* SYM_NSumTerms;
extern const char* SYM_NSumExtraTerms;
extern const char* SYM_NProduct;
extern const char* SYM_NProductFactors;
extern const char* SYM_NProductExtraFactors;
extern const char* SYM_VerifyConvergence;
extern const char* SYM_EulerMaclaurin;
extern const char* SYM_AlternatingSigns;
extern const char* SYM_WynnEpsilon;
extern const char* SYM_Compiled;
extern const char* SYM_RealExponent;
extern const char* SYM_Negative;
extern const char* SYM_NonCommutativeMultiply;
extern const char* SYM_NonNegative;
extern const char* SYM_NonPositive;
extern const char* SYM_NegativeDefiniteMatrixQ;
extern const char* SYM_NextPrime;
extern const char* SYM_NonConstants;
extern const char* SYM_None;
extern const char* SYM_TimeObject;
extern const char* SYM_DateObject;
extern const char* SYM_Normalize;
extern const char* SYM_NormFunction;
extern const char* SYM_Not;
extern const char* SYM_NotElement;
extern const char* SYM_Nothing;
extern const char* SYM_Null;
extern const char* SYM_NullSpace;
extern const char* SYM_NumericFunction;
extern const char* SYM_OneIdentity;
extern const char* SYM_Optional;
extern const char* SYM_OptionsPattern;
/* MatchEnv keys under which an OptionsPattern match records its options and
 * its head (not symbols a user can write: the '$' at both ends). */
extern const char* SYM_EnvOptionsPattern;
extern const char* SYM_EnvOptionsPatternHead;
/* The failure sentinel of a scoped rule condition (symtab.c). */
extern const char* SYM_ScopedConditionFail;
extern const char* SYM_Options;
extern const char* SYM_OptionValue;
extern const char* SYM_SetOptions;
extern const char* SYM_ZeroTest;
extern const char* SYM_Or;
extern const char* SYM_Order;
extern const char* SYM_Ordering;
extern const char* SYM_Orderless;
extern const char* SYM_Overflow;
extern const char* SYM_Underflow;
extern const char* SYM_General;
extern const char* SYM_Parameter;
extern const char* SYM_ParameterVariables;
extern const char* SYM_Part;
extern const char* SYM_Partition;
extern const char* SYM_PartitionsP;
extern const char* SYM_PartitionsQ;
extern const char* SYM_PadRight;
extern const char* SYM_PadLeft;
extern const char* SYM_Pattern;
extern const char* SYM_PatternTest;
extern const char* SYM_Pause;
extern const char* SYM_Pi;
extern const char* SYM_Piecewise;
extern const char* SYM_Pivoting;
extern const char* SYM_Plus;
extern const char* SYM_Pochhammer;
extern const char* SYM_PolyGamma;
extern const char* SYM_PollardRho;
extern const char* SYM_PolynomialGCD;
extern const char* SYM_Polynomials;
extern const char* SYM_Positive;
extern const char* SYM_PositiveDefiniteMatrixQ;
extern const char* SYM_PossibleZeroQ;
extern const char* SYM_Power;
extern const char* SYM_PowerExpand;
extern const char* SYM_PrecisionGoal;
extern const char* SYM_Prime;
extern const char* SYM_Primes;
extern const char* SYM_Product;
extern const char* SYM_ProductLog;
extern const char* SYM_PrimitiveRoot;
extern const char* SYM_PrimitiveRootList;
extern const char* SYM_Protect;
extern const char* SYM_Protected;
extern const char* SYM_PseudoInverse;
extern const char* SYM_Put;
extern const char* SYM_Get;
extern const char* SYM_PutAppend;
extern const char* SYM_QRDecomposition;
extern const char* SYM_Quartics;
extern const char* SYM_Quit;
extern const char* SYM_Quiet;
extern const char* SYM_Quotient;
extern const char* SYM_QuotientRemainder;
extern const char* SYM_Radius;
extern const char* SYM_Range;
extern const char* SYM_RankedMax;
extern const char* SYM_RankedMin;
extern const char* SYM_Rational;
extern const char* SYM_RationalFunctions;
extern const char* SYM_Rationals;
extern const char* SYM_Ratios;
extern const char* SYM_Re;
extern const char* SYM_ReIm;
extern const char* SYM_Remove;
extern const char* SYM_Real;
extern const char* SYM_RealDigits;
extern const char* SYM_RealBlockDiagonalForm;
extern const char* SYM_FindInstance;
extern const char* SYM_CylindricalDecomposition;
extern const char* SYM_Reals;
extern const char* SYM_Reduce;
extern const char* SYM_Refine;
extern const char* SYM_Repeated;
extern const char* SYM_RepeatedNull;
extern const char* SYM_Rescale;
extern const char* SYM_Resolve;
extern const char* SYM_Return;
extern const char* SYM_InternalDoNested;   /* Internal`DoNested: inner level of a multi-iterator Do */
extern const char* SYM_Reverse;
extern const char* SYM_AppendTo;
extern const char* SYM_PrependTo;
extern const char* SYM_Normal;
extern const char* SYM_Most;
extern const char* SYM_Rest;
extern const char* SYM_Append;
extern const char* SYM_Prepend;
extern const char* SYM_Root;
extern const char* SYM_RootSum;
extern const char* SYM_RotateLeft;
extern const char* SYM_RotateRight;
extern const char* SYM_Round;
extern const char* SYM_Rule;
extern const char* SYM_RuleDelayed;
extern const char* SYM_RuntimeAttributes;
extern const char* SYM_RuntimeOptions;
extern const char* SYM_SameQ;
extern const char* SYM_SameTest;
extern const char* SYM_Scale;
extern const char* SYM_Scan;
extern const char* SYM_Sec;
extern const char* SYM_Sech;
extern const char* SYM_Sequence;
extern const char* SYM_SequenceHold;
extern const char* SYM_Locked;
extern const char* SYM_ReadProtected;
extern const char* SYM_SequenceLimit;
extern const char* SYM_SeriesData;
extern const char* SYM_Set;
extern const char* SYM_SetDelayed;
#if UP_VALUES
/* UpValues subsystem (trial). Grouped so the feature's symbols add/remove as a
 * unit; the printer and list-setter intercepts compare head pointers against
 * these, so they must be interned (not just used by string). */
extern const char* SYM_UpValues;
extern const char* SYM_FormatValues;
extern const char* SYM_NValues;
extern const char* SYM_SubValues;
extern const char* SYM_Attributes;
extern const char* SYM_Format;
extern const char* SYM_MakeBoxes;
extern const char* SYM_SequenceForm;
extern const char* SYM_FormatType;
extern const char* SYM_FortranForm;
extern const char* SYM_CForm;
extern const char* SYM_PageWidth;
extern const char* SYM_UpSet;
extern const char* SYM_UpSetDelayed;
extern const char* SYM_TagSet;
extern const char* SYM_TagSetDelayed;
extern const char* SYM_TagUnset;
extern const char* SYM_Definition;
extern const char* SYM_DownValues;
extern const char* SYM_OwnValues;
#endif
/* LeanForm display wrapper (print_lean.c); outside the UP_VALUES block. */
extern const char* SYM_LeanForm;
extern const char* SYM_ShanksSquareForms;
extern const char* SYM_Shortest;
extern const char* SYM_Sign;
extern const char* SYM_Sin;
extern const char* SYM_SingularValueDecomposition;
extern const char* SYM_Sinh;
extern const char* SYM_Slot;
extern const char* SYM_SlotSequence;
extern const char* SYM_Solve;
extern const char* SYM_SolveAlways;
extern const char* SYM_SolvePolynomialEquality;
extern const char* SYM_Sort;
extern const char* SYM_SortBy;
extern const char* SYM_Span;
extern const char* SYM_SpellingCorrection;
extern const char* SYM_Split;
extern const char* SYM_Sqrt;
extern const char* SYM_SquareFreeQ;
extern const char* SYM_SquareMatrixQ;
extern const char* SYM_StepMonitor;
extern const char* SYM_String;
/* ReadList and its read types / separator options (src/io/readlist.c). */
extern const char* SYM_ReadList;
extern const char* SYM_EndOfFile;
extern const char* SYM_Byte;
extern const char* SYM_Character;
extern const char* SYM_Word;
extern const char* SYM_Record;
extern const char* SYM_Number;
extern const char* SYM_Expression;
extern const char* SYM_RecordSeparators;
extern const char* SYM_WordSeparators;
extern const char* SYM_TokenWords;
extern const char* SYM_NullRecords;
extern const char* SYM_NullWords;
/* Read and the stream layer (src/io/read.c, src/io/streams.c). */
extern const char* SYM_Read;
extern const char* SYM_OpenRead;
extern const char* SYM_OpenWrite;
extern const char* SYM_OpenAppend;
extern const char* SYM_Close;
extern const char* SYM_Cross;
extern const char* SYM_Streams;
extern const char* SYM_StreamPosition;
extern const char* SYM_SetStreamPosition;
extern const char* SYM_Write;
extern const char* SYM_WriteString;
extern const char* SYM_InputStream;
extern const char* SYM_OutputStream;
extern const char* SYM_File;
extern const char* SYM_URL;
extern const char* SYM_SubresultantPolynomials;
extern const char* SYM_Subresultants;
extern const char* SYM_SubspaceSize;
extern const char* SYM_Switch;
extern const char* SYM_Symbol;
extern const char* SYM_SymmetricMatrixQ;
extern const char* SYM_Table;
extern const char* SYM_Take;
extern const char* SYM_Tally;
extern const char* SYM_Tan;
extern const char* SYM_TargetFunctions;
extern const char* SYM_Tanh;
extern const char* SYM_TargetStructure;
extern const char* SYM_TeXForm;
extern const char* SYM_TraditionalForm;
extern const char* SYM_StandardForm;
extern const char* SYM_Temporary;
extern const char* SYM_Terms;
extern const char* SYM_Thread;
extern const char* SYM_Throw;
extern const char* SYM_SystemException;
extern const char* SYM_Catch;
extern const char* SYM_Goto;
extern const char* SYM_Label;
extern const char* SYM_Sow;
extern const char* SYM_Reap;
extern const char* SYM_TimeConstrained;
extern const char* SYM_CPUTimeConstrained;   /* Internal`CPUTimeConstrained: internal CPU-time budget */
extern const char* SYM_MemoryConstrained;
extern const char* SYM_PropagateAborts;
extern const char* SYM_Times;
extern const char* SYM_ToeplitzMatrix;
extern const char* SYM_Tolerance;
extern const char* SYM_Transpose;
extern const char* SYM_ToExpression;
extern const char* SYM_ToNumberField;
extern const char* SYM_ToRadicals;
extern const char* SYM_ToString;
extern const char* SYM_Total;
extern const char* SYM_TrialDivision;
extern const char* SYM_Trig;
extern const char* SYM_TrigExpand;
extern const char* SYM_TrigFactor;
extern const char* SYM_TrigReduce;
extern const char* SYM_TrigRoundtrip;
extern const char* SYM_TrigToExp;
extern const char* SYM_ExpToTrig;
extern const char* SYM_True;
extern const char* SYM_TwoSided;
extern const char* SYM_Undefined;
extern const char* SYM_Unequal;
extern const char* SYM_Unevaluated;
extern const char* SYM_Union;
extern const char* SYM_Unprotect;
extern const char* SYM_UnitStep;
extern const char* SYM_UnitBox;
extern const char* SYM_UnitTriangle;
extern const char* SYM_HeavisidePi;
extern const char* SYM_HeavisideLambda;
extern const char* SYM_Unitize;
extern const char* SYM_Ramp;
extern const char* SYM_UnitVector;
extern const char* SYM_UnixTime;
extern const char* SYM_UnsameQ;
extern const char* SYM_Unset;
extern const char* SYM_UpTo;
extern const char* SYM_UpperTriangularMatrixQ;
extern const char* SYM_VandermondeMatrix;
extern const char* SYM_VectorQ;
extern const char* SYM_Verbatim;
extern const char* SYM_Dispatch;
extern const char* SYM_PatternSequence;
extern const char* SYM_OrderlessPatternSequence;
extern const char* SYM_VerifySolutions;
extern const char* SYM_Which;
extern const char* SYM_While;
extern const char* SYM_With;
extern const char* SYM_WorkingPrecision;
extern const char* SYM_WynnDegree;
extern const char* SYM_Xor;
extern const char* SYM_Nand;
extern const char* SYM_Nor;
extern const char* SYM_Xnor;
extern const char* SYM_StieltjesGamma;
extern const char* SYM_Zeta;
extern const char* SYM_HurwitzZeta;
extern const char* SYM_DirichletL;
extern const char* SYM_WeierstrassP;
extern const char* SYM_WeierstrassPPrime;
extern const char* SYM_WeierstrassZeta;
extern const char* SYM_WeierstrassSigma;
extern const char* SYM_DirichletCharacter;
extern const char* SYM_BernoulliB;
extern const char* SYM_EulerE;
extern const char* SYM_PolyLog;
extern const char* SYM_LerchPhi;
extern const char* SYM_DoublyInfinite;
extern const char* SYM_IncludeSingularTerm;

/* Legitimate uncached builtins and system variables migrated to cached
 * SYM_* pointers (2026-06-16). Excludes context-qualified/private and
 * dummy symbols, which must never be cached. */
extern const char* SYM_Apply;
extern const char* SYM_Cancel;
extern const char* SYM_Cases;
extern const char* SYM_Coefficient;
extern const char* SYM_CoefficientList;
extern const char* SYM_Collect;
extern const char* SYM_Constant;
extern const char* SYM_Count;
extern const char* SYM_D;
extern const char* SYM_Decrement;
extern const char* SYM_Default;
extern const char* SYM_Denominator;
extern const char* SYM_Det;
extern const char* SYM_Permanent;
extern const char* SYM_Diagonal;
extern const char* SYM_DiagonalMatrix;
extern const char* SYM_Dot;
extern const char* SYM_Exists;
extern const char* SYM_Expand;
extern const char* SYM_ExpandAll;
extern const char* SYM_Exponent;
extern const char* SYM_Extract;
extern const char* SYM_Factorial;
extern const char* SYM_Factorial2;
extern const char* SYM_FreeQ;
extern const char* SYM_IdentityMatrix;
extern const char* SYM_In;
extern const char* SYM_Increment;
extern const char* SYM_Information;
extern const char* SYM_LongForm;
extern const char* SYM_Map;
extern const char* SYM_MapAll;
extern const char* SYM_MapAt;
extern const char* SYM_Mean;
extern const char* SYM_Median;
extern const char* SYM_MemberQ;
extern const char* SYM_N;
extern const char* SYM_Names;
extern const char* SYM_Norm;
extern const char* SYM_Numerator;
extern const char* SYM_NumericQ;
extern const char* SYM_O;
extern const char* SYM_Out;
extern const char* SYM_PolynomialExtendedGCD;
extern const char* SYM_PolynomialLCM;
extern const char* SYM_PolynomialQ;
extern const char* SYM_PolynomialQuotient;
extern const char* SYM_PolynomialQuotientRemainder;
extern const char* SYM_PolynomialReduce;
extern const char* SYM_PolynomialRemainder;
extern const char* SYM_PolynomialMod;
extern const char* SYM_Discriminant;
extern const char* SYM_CountRoots;
extern const char* SYM_Position;
extern const char* SYM_PreDecrement;
extern const char* SYM_PreIncrement;
extern const char* SYM_Quartiles;
extern const char* SYM_RandomInteger;
extern const char* SYM_RandomPrime;
extern const char* SYM_RandomSeeding;
extern const char* SYM_RegularExpression;
extern const char* SYM_ReplaceAll;
extern const char* SYM_ReplaceRepeated;
extern const char* SYM_Resultant;
extern const char* SYM_RowReduce;
extern const char* SYM_Simplify;
extern const char* SYM_StringDrop;
extern const char* SYM_StringInsert;
extern const char* SYM_StringPart;
extern const char* SYM_StringReplacePart;
extern const char* SYM_StringReverse;
extern const char* SYM_StringTake;
extern const char* SYM_StringTrim;
extern const char* SYM_StringSplit;
extern const char* SYM_StringExtract;
extern const char* SYM_StringPartition;
extern const char* SYM_StringRepeat;
extern const char* SYM_StringPadLeft;
extern const char* SYM_StringPadRight;
extern const char* SYM_StringRiffle;
extern const char* SYM_StringCount;
/* The substring-predicate family; each builds its own head back into a
 * Function[...] for the operator (curried) form. */
extern const char* SYM_StringContainsQ;
extern const char* SYM_StringFreeQ;
extern const char* SYM_StringStartsQ;
extern const char* SYM_StringEndsQ;
extern const char* SYM_StringQ;
/* String-pattern (StringExpression) heads and the IgnoreCase option, used by the
 * regex string family (StringSplit / StringCases / StringCount / StringReplace /
 * StringMatchQ). */
extern const char* SYM_StringExpression;
extern const char* SYM_StringJoin;
extern const char* SYM_Whitespace;
extern const char* SYM_WhitespaceCharacter;
extern const char* SYM_WordCharacter;
extern const char* SYM_LetterCharacter;
extern const char* SYM_DigitCharacter;
extern const char* SYM_NumberString;
extern const char* SYM_StartOfString;
extern const char* SYM_EndOfString;
extern const char* SYM_IgnoreCase;
extern const char* SYM_Overlaps;
extern const char* SYM_SubresultantPolynomialRemainders;
extern const char* SYM_Subtract;
extern const char* SYM_Sum;
extern const char* SYM_Together;
extern const char* SYM_Rationalize;
extern const char* SYM_Variables;
extern const char* SYM_Variance;
extern const char* SYM_Moment;
extern const char* SYM_CentralMoment;
extern const char* SYM_StandardDeviation;
extern const char* SYM_DollarAborted;
extern const char* SYM_DollarAssumptions;
extern const char* SYM_DollarEpilog;
extern const char* SYM_DollarFailed;
extern const char* SYM_DollarPackages;
extern const char* SYM_DollarContextAliases;
extern const char* SYM_DollarPath;
extern const char* SYM_Needs;
extern const char* SYM_Indexed;
extern const char* SYM_InternalDeclarePackageLoad;
extern const char* SYM_DollarLine;
extern const char* SYM_DollarIgnoreEOF;
extern const char* SYM_DollarMessageList;
extern const char* SYM_Dialog;
extern const char* SYM_DialogSymbols;
extern const char* SYM_DialogProlog;
extern const char* SYM_Monitor;
extern const char* SYM_SlashCommand;
extern const char* SYM_DollarMaxExtraPrecision;
extern const char* SYM_DollarMinPrecision;
extern const char* SYM_DollarMaxPrecision;
extern const char* SYM_InternalEqualTolerance;   /* Internal`$EqualTolerance */
extern const char* SYM_IntegrateLastCascadeStage;   /* Integrate`$LastCascadeStage: the stage that closed the last outermost Automatic Integrate */
extern const char* SYM_InternalNIntegrateMonitor; /* Internal`NIntegrateMonitor: EvaluationMonitor holder */
extern const char* SYM_InternalSameQTolerance;   /* Internal`$SameQTolerance */
extern const char* SYM_DollarModuleNumber;
extern const char* SYM_DollarRecursionLimit;
extern const char* SYM_DollarAutoCompilation;
extern const char* SYM_DollarAutoArrayPacking;
extern const char* SYM_DollarRaylibVerbose;
extern const char* SYM_DollarSimplifyDebug;
extern const char* SYM_DollarruSimplify;
extern const char* SYM_DollarVersion;
extern const char* SYM_DollarVersionNumber;

/* Graphics engine (src/graphics/): primitives, style directives, and
 * Graphics[]/Show[]/Plot[] plus Plot's option names. MaxRecursion is
 * shared with the existing NIntegrate/ND option of the same name above. */
extern const char* SYM_Graphics;
extern const char* SYM_Graphics3D;
extern const char* SYM_Point;
extern const char* SYM_Line;
extern const char* SYM_Rectangle;
extern const char* SYM_Circle;
extern const char* SYM_Disk;
extern const char* SYM_Annulus;
extern const char* SYM_Area;
extern const char* SYM_Triangle;
extern const char* SYM_Ball;
extern const char* SYM_ConvexHullRegion;
extern const char* SYM_Sphere;
extern const char* SYM_RegionMeasure;
extern const char* SYM_Cuboid;
extern const char* SYM_Perimeter;
extern const char* SYM_RegionCentroid;
extern const char* SYM_RegionMember;
extern const char* SYM_HaarWavelet;
extern const char* SYM_DaubechiesWavelet;
extern const char* SYM_Polygon;
extern const char* SYM_Text;
extern const char* SYM_Show;
extern const char* SYM_Plot;
extern const char* SYM_Plot3D;
extern const char* SYM_ParametricPlot;
extern const char* SYM_ParametricPlot3D;
extern const char* SYM_Lighting;
extern const char* SYM_BoxRatios;
extern const char* SYM_RGBColor;
extern const char* SYM_GrayLevel;
extern const char* SYM_MeshStyle;
extern const char* SYM_AbsoluteOptions;
extern const char* SYM_GraphicsRow;
extern const char* SYM_GraphicsGrid;
extern const char* SYM_GraphicsArray;
extern const char* SYM_CMYKColor;
extern const char* SYM_Opacity;
extern const char* SYM_Thickness;
extern const char* SYM_PointSize;
extern const char* SYM_AbsoluteThickness;
extern const char* SYM_AbsolutePointSize;
extern const char* SYM_Dashing;
extern const char* SYM_AbsoluteDashing;
extern const char* SYM_Directive;
extern const char* SYM_Dashed;
extern const char* SYM_Dotted;
extern const char* SYM_DotDashed;
extern const char* SYM_Thick;
extern const char* SYM_Thin;
extern const char* SYM_Tiny;
extern const char* SYM_Small;
extern const char* SYM_Medium;
extern const char* SYM_Large;
extern const char* SYM_PlotPoints;
extern const char* SYM_MaxPlotPoints;
extern const char* SYM_Mesh;
extern const char* SYM_PlotRange;
extern const char* SYM_PlotStyle;
extern const char* SYM_Axes;
extern const char* SYM_AxesLabel;
extern const char* SYM_Frame;
extern const char* SYM_FrameStyle;
extern const char* SYM_FrameTicks;
extern const char* SYM_PlotLabel;
extern const char* SYM_AspectRatio;
extern const char* SYM_Background;
extern const char* SYM_Backsubstitution;
extern const char* SYM_ImageSize;
extern const char* SYM_AxesOrigin;
extern const char* SYM_AxesStyle;
extern const char* SYM_TicksStyle;
extern const char* SYM_Ticks;
extern const char* SYM_FrameLabel;
extern const char* SYM_RotateLabel;
extern const char* SYM_PlotRangePadding;
extern const char* SYM_GridLines;
extern const char* SYM_GridLinesStyle;
extern const char* SYM_Prolog;
extern const char* SYM_Epilog;
/* Named color constants (RGBColor[...] equivalents), recognized anywhere a
 * graphics style directive is read. */
extern const char* SYM_Black;
extern const char* SYM_White;
extern const char* SYM_Gray;
extern const char* SYM_LightGray;
extern const char* SYM_Red;
extern const char* SYM_Green;
extern const char* SYM_Blue;
extern const char* SYM_Cyan;
extern const char* SYM_Magenta;
extern const char* SYM_Yellow;
extern const char* SYM_Orange;
extern const char* SYM_Pink;
extern const char* SYM_Purple;
extern const char* SYM_Brown;
extern const char* SYM_LightRed;
extern const char* SYM_LightGreen;
extern const char* SYM_LightBlue;
extern const char* SYM_LightCyan;
extern const char* SYM_LightMagenta;
extern const char* SYM_LightYellow;
extern const char* SYM_LightBrown;
extern const char* SYM_LightOrange;
extern const char* SYM_LightPink;
extern const char* SYM_LightPurple;
extern const char* SYM_Hue;
extern const char* SYM_ColorFunction;
extern const char* SYM_ColorFunctionScaling;
extern const char* SYM_ColorRules;
extern const char* SYM_Filling;
extern const char* SYM_FillingStyle;
extern const char* SYM_Axis;
extern const char* SYM_Bottom;
extern const char* SYM_Top;
extern const char* SYM_PlotLegends;
extern const char* SYM_RegionFunction;
extern const char* SYM_LabelStyle;
/* Internal: carries Plot's per-curve legend swatch colors and labels
 * inside the returned Graphics[...] for draw_legend() to read. */
extern const char* SYM_PlotLegendData;
/* Internal: carries Plot's function/var/options inside the returned
 * Graphics[...] so the renderer can re-sample adaptively on zoom. */
extern const char* SYM_PlotResample;
extern const char* SYM_ListPlot;     /* ListPlot[data, opts...] */
extern const char* SYM_Joined;       /* ListPlot option: connect points */
extern const char* SYM_DataRange;    /* ListPlot option: x-range for heights */
extern const char* SYM_PlotMarkers;  /* ListPlot option: point glyphs */

/* StreamPlot[{fx,fy}, {x,...}, {y,...}, opts...] */
extern const char* SYM_StreamPlot;
extern const char* SYM_Arrow;          /* Arrow[{{x1,y1},...}] primitive */
extern const char* SYM_StreamPoints;   /* seed density/placement */
extern const char* SYM_StreamScale;    /* stream length control */
extern const char* SYM_StreamStyle;    /* style directives for streams */
extern const char* SYM_StreamColorFunction; /* color by position/speed */
extern const char* SYM_StreamAnimate;  /* True = emit AnimatedStreamline instead of Line */
extern const char* SYM_AnimatedStreamline; /* AnimatedStreamline[{pts...}] primitive */
extern const char* SYM_StreamColorBar;      /* internal: color-scale bar metadata */
extern const char* SYM_BarChartLabels;     /* internal: screen-space bar category labels */
extern const char* SYM_ScalingFunctions;  /* axis-transform option                        */
extern const char* SYM_ScalingMeta;       /* internal: $ScalingMeta[sf_x_int, sf_y_int]  */

/* ContourPlot[f, {x,...}, {y,...}, opts...] */
extern const char* SYM_ContourPlot;
extern const char* SYM_Contours;        /* integer or list of explicit levels */
extern const char* SYM_ContourStyle;    /* style directive(s) for the contour lines */
extern const char* SYM_ContourLabels;   /* True/False: draw z-value labels on contours */
extern const char* SYM_ContourShading;  /* True/False/Automatic: fill between contours */

/* DensityPlot[f, {x,...}, {y,...}, opts...] */
extern const char* SYM_DensityPlot;

/* ArrayPlot[array, opts...] */
extern const char* SYM_ArrayPlot;

/* ComplexPlot[f, {z, zmin, zmax}, opts...] / ComplexPlot3D[...] */
extern const char* SYM_ComplexPlot;
extern const char* SYM_ComplexPlot3D;

/* BarChart[data, opts...] / Histogram[data, opts...] */
extern const char* SYM_BarChart;
extern const char* SYM_Histogram;
extern const char* SYM_BarSpacing;    /* gap between bars (fraction of bar width) */
extern const char* SYM_ChartStyle;    /* color/style list for bars */
extern const char* SYM_ChartLabels;   /* x-axis label list */

/* VectorPlot[{vx,vy}, {x,...}, {y,...}, opts...] */
extern const char* SYM_VectorPlot;
extern const char* SYM_VectorPoints;  /* integer grid density, or Automatic */
extern const char* SYM_VectorScale;   /* Automatic (uniform) | None (prop.) | fraction */
extern const char* SYM_VectorStyle;   /* style directive(s) for arrows */

/* Animate[expr, {t, tmin, tmax}, opts...] */
extern const char* SYM_Animate;
extern const char* SYM_AnimationDirection;   /* Forward | Backward | ForwardBackward | BackwardForward */
extern const char* SYM_AnimationRate;        /* parameter units per second */
extern const char* SYM_AnimationRepetitions; /* integer or Infinity */
extern const char* SYM_AnimationRunning;     /* True | False (start state) */
extern const char* SYM_AppearanceElements;   /* list of control elements, All, or None */
extern const char* SYM_DefaultDuration;      /* seconds per full loop */
extern const char* SYM_ControlPlacement;     /* Bottom | Top | Left | Right */
extern const char* SYM_RefreshRate;          /* target display FPS */

/* Manipulate[expr, {u, umin, umax}, ...] */
extern const char* SYM_Manipulate;
/* AnimationDirection values */
extern const char* SYM_Forward;
extern const char* SYM_Backward;
extern const char* SYM_ForwardBackward;
extern const char* SYM_BackwardForward;

/* FLINT` context: direct REPL access to the FLINT-backed kernels that also
 * accelerate the corresponding System` builtins transparently. Each is a thin
 * wrapper over src/poly/flint_bridge.c (and, later, the matrix / numeric
 * bridges). Registered in the owning subsystem's *_init(); return NULL (input
 * out of scope) or when built without FLINT, so callers see an unevaluated
 * FLINT`f[...]. */
extern const char* SYM_FLINT_PolynomialGCD;   /* FLINT`PolynomialGCD[a,b] */
extern const char* SYM_FLINT_Resultant;       /* FLINT`Resultant[a,b,x]   */
extern const char* SYM_FLINT_Factor;          /* FLINT`Factor[p]          */
extern const char* SYM_FLINT_FactorSquareFree;/* FLINT`FactorSquareFree[p]*/
extern const char* SYM_FLINT_PolynomialHermiteForm;      /* FLINT`PolynomialHermiteForm[m,x,..]      */
extern const char* SYM_FLINT_PolynomialDetAdjugate;      /* FLINT`PolynomialDetAdjugate[m,x,..]      */
extern const char* SYM_FLINT_PolynomialWeakPopovForm;    /* FLINT`PolynomialWeakPopovForm[m,x,s,..]  */
extern const char* SYM_FLINT_PolynomialPrincipalRow; /* FLINT`PolynomialPrincipalRow[m,x,s,den,..] */
extern const char* SYM_FLINT_PolynomialPowerPrincipalRow; /* FLINT`PolynomialPowerPrincipalRow[m,x,{a,b},s,den,t,..] */
extern const char* SYM_FLINT_PolynomialQuotientRemainder;/* FLINT`PolynomialQuotientRemainder[a,b,x,..] */
extern const char* SYM_FLINT_PolynomialExtendedGCD;      /* FLINT`PolynomialExtendedGCD[a,b,x,..]    */
extern const char* SYM_FLINT_FiniteFieldReduce;          /* FLINT`FiniteFieldReduce[e, opts]        */
extern const char* SYM_FLINT_PolynomialStructureConstants; /* FLINT`PolynomialStructureConstants[R,Wi,g,L,x,..] */
extern const char* SYM_FLINT_PolynomialReducedCoordinates; /* FLINT`PolynomialReducedCoordinates[R,s,V,x,..] */
extern const char* SYM_FLINT_PolynomialCharacteristicPolynomial; /* FLINT`PolynomialCharacteristicPolynomial[M,x,..] */
extern const char* SYM_FLINT_PolynomialLinearSolve;      /* FLINT`PolynomialLinearSolve[A,B,x,..]     */
extern const char* SYM_FLINT_FieldRowReduce;            /* FLINT`FieldRowReduce[A,x,..]            */
extern const char* SYM_FLINT_PolynomialFieldGCD;         /* FLINT`PolynomialFieldGCD[a,b,x,..]       */
extern const char* SYM_FLINT_PolynomialFieldResultant;   /* FLINT`PolynomialFieldResultant[a,b,x,..] */
extern const char* SYM_FLINT_Det;             /* FLINT`Det[m]             */
extern const char* SYM_FLINT_Inverse;         /* FLINT`Inverse[m]         */
extern const char* SYM_FLINT_LinearSolve;     /* FLINT`LinearSolve[m,b]   */
extern const char* SYM_FLINT_RowReduce;       /* FLINT`RowReduce[m]       */
extern const char* SYM_FLINT_MatrixRank;      /* FLINT`MatrixRank[m]      */
extern const char* SYM_FLINT_Zeta;            /* FLINT`Zeta[s]            */
extern const char* SYM_FLINT_HurwitzZeta;     /* FLINT`HurwitzZeta[s,a]   */
extern const char* SYM_FLINT_PolyGamma;       /* FLINT`PolyGamma[n,z]     */
extern const char* SYM_FLINT_StieltjesGamma;  /* FLINT`StieltjesGamma[n]  */

/* Graph subsystem (src/graph/): the Graph head, its edge constructors, and
 * every builtin head. Graphs are ordinary Expr trees
 * Graph[List[verts...], List[edges...]]; no new EXPR_* tag. SYM_Rule and
 * SYM_Graphics primitives (Line/Point/Disk/Text) are reused, not re-declared. */
extern const char* SYM_Graph;
extern const char* SYM_DirectedEdge;
extern const char* SYM_UndirectedEdge;
extern const char* SYM_TwoWayRule;
extern const char* SYM_GraphQ;
extern const char* SYM_DirectedGraphQ;
extern const char* SYM_ConnectedGraphQ;
extern const char* SYM_VertexList;
extern const char* SYM_EdgeList;
extern const char* SYM_VertexCount;
extern const char* SYM_EdgeCount;
extern const char* SYM_AdjacencyList;
extern const char* SYM_VertexDegree;
extern const char* SYM_VertexInDegree;
extern const char* SYM_VertexOutDegree;
extern const char* SYM_AdjacencyMatrix;
extern const char* SYM_IncidenceMatrix;
extern const char* SYM_AdjacencyGraph;
extern const char* SYM_CompleteGraph;
extern const char* SYM_CycleGraph;
extern const char* SYM_PathGraph;
extern const char* SYM_StarGraph;
extern const char* SYM_RandomGraph;
extern const char* SYM_FindShortestPath;
extern const char* SYM_GraphDistance;
extern const char* SYM_ConnectedComponents;
extern const char* SYM_WeaklyConnectedComponents;
extern const char* SYM_StronglyConnectedComponents;
extern const char* SYM_FindSpanningTree;
extern const char* SYM_VertexConnectivity;
extern const char* SYM_GraphPlot;
extern const char* SYM_FindVertexColoring;
extern const char* SYM_EdgeWeight;
extern const char* SYM_EdgeCapacity;
extern const char* SYM_DirectedEdges;
extern const char* SYM_BernoulliGraphDistribution;
extern const char* SYM_IncludeConstantBasis;
extern const char* SYM_WeightedAdjacencyMatrix;

/* GraphPlot / HypergraphPlot options, and the Text/Arrow styling heads the
 * PDF exporter honours (Style, FontSize, Arrowheads). */
extern const char* SYM_VertexCoordinates;
extern const char* SYM_VertexLabels;
extern const char* SYM_GraphLayout;
extern const char* SYM_GraphHighlight;
extern const char* SYM_VertexStyle;
extern const char* SYM_EdgeStyle;
extern const char* SYM_EdgeLabels;
extern const char* SYM_VertexSize;
extern const char* SYM_HypergraphPlot;
extern const char* SYM_Arrowheads;
extern const char* SYM_Style;
extern const char* SYM_FontSize;

/* NumberForm + Row (numeric-display formatting) and NumberForm's option
 * names. NumberForm is a print wrapper handled in print.c; the option-name
 * pointers are compared by identity in numberform.c's option parser. */
extern const char* SYM_NumberForm;
extern const char* SYM_Row;
extern const char* SYM_DigitBlock;
extern const char* SYM_ExponentFunction;
extern const char* SYM_ExponentStep;
extern const char* SYM_NumberFormat;
extern const char* SYM_NumberMultiplier;
extern const char* SYM_NumberPadding;
extern const char* SYM_NumberPoint;
extern const char* SYM_NumberSeparator;
extern const char* SYM_NumberSigns;
extern const char* SYM_ScientificNotationThreshold;
extern const char* SYM_SignPadding;
extern const char* SYM_DefaultPrintPrecision;

/* Names compared by identity in place of strcmp against a literal across
 * the image, box, string-predicate, functional-programming, ML and
 * calculus modules.  Each was already interned (and so flagged System`)
 * at startup, so caching the pointer here changes no behaviour. */
extern const char* SYM_AddTo;
extern const char* SYM_AllTrue;
extern const char* SYM_AnyTrue;
extern const char* SYM_C;
extern const char* SYM_DigitQ;
extern const char* SYM_DiracDelta;
extern const char* SYM_DivideBy;
extern const char* SYM_Dt;
extern const char* SYM_EuclideanDistance;
extern const char* SYM_EulerPhi;
extern const char* SYM_EvenQ;
extern const char* SYM_First;
extern const char* SYM_FixedPoint;
extern const char* SYM_FixedPointList;
extern const char* SYM_Fold;
extern const char* SYM_FoldList;
extern const char* SYM_GCD;
extern const char* SYM_Image;
extern const char* SYM_Image3D;
extern const char* SYM_IntegerQ;
extern const char* SYM_LCM;
extern const char* SYM_Last;
extern const char* SYM_Length;
extern const char* SYM_LengthWhile;
extern const char* SYM_LetterQ;
extern const char* SYM_LowerCaseQ;
extern const char* SYM_ManhattanDistance;
extern const char* SYM_MetaCharacters;
extern const char* SYM_Minus;
extern const char* SYM_Nest;
extern const char* SYM_NestList;
extern const char* SYM_NestWhile;
extern const char* SYM_NestWhileList;
extern const char* SYM_NoneTrue;
extern const char* SYM_NormalDistribution;
extern const char* SYM_OddQ;
extern const char* SYM_OperatingSystem;
extern const char* SYM_OverscriptBox;
extern const char* SYM_PrimeQ;
extern const char* SYM_ProgressReporting;
extern const char* SYM_RowBox;
extern const char* SYM_Subscript;
extern const char* SYM_Subsuperscript;
extern const char* SYM_FractionBox;
extern const char* SYM_SqrtBox;
extern const char* SYM_RadicalBox;
extern const char* SYM_TemplateBox;
extern const char* SYM_FormBox;
extern const char* SYM_GridBox;
extern const char* SYM_MultilineFunction;
extern const char* SYM_SyntaxForm;
extern const char* SYM_ErrorBox;
extern const char* SYM_Select;
extern const char* SYM_Series;
extern const char* SYM_SquaredEuclideanDistance;
extern const char* SYM_SubscriptBox;
extern const char* SYM_SubsuperscriptBox;
extern const char* SYM_SubtractFrom;
extern const char* SYM_SuperscriptBox;
extern const char* SYM_TagBox;
extern const char* SYM_TakeWhile;
extern const char* SYM_TimesBy;
extern const char* SYM_TrueQ;
extern const char* SYM_UniformDistribution;
extern const char* SYM_ExponentialDistribution;
extern const char* SYM_BinomialDistribution;
extern const char* SYM_PoissonDistribution;
extern const char* SYM_ChiSquareDistribution;
extern const char* SYM_BetaDistribution;
extern const char* SYM_GammaDistribution;
extern const char* SYM_ErlangDistribution;
extern const char* SYM_StudentTDistribution;
extern const char* SYM_FRatioDistribution;
extern const char* SYM_UpperCaseQ;

/* Populate every SYM_* by interning its name string. Idempotent: safe
 * to call repeatedly. Must run before any consumer reads a SYM_*
 * pointer; in practice it is called from core_init(). */
void sym_names_init(void);

#ifdef __cplusplus
}
#endif

/* Algebraic-curves package (src/alg_curves/). */
extern const char* SYM_AlgebraicCurve;
extern const char* SYM_AlgebraicCurveQ;
extern const char* SYM_HomogenizeCurve;
extern const char* SYM_NewtonPolygon;
extern const char* SYM_PuiseuxSeries;
extern const char* SYM_AlgebraicCurveSingularities;
extern const char* SYM_AlgebraicCurveGenus;
extern const char* SYM_IntegralBasis;
extern const char* SYM_HolomorphicDifferentials;
extern const char* SYM_CurveDivisor;
extern const char* SYM_RiemannRochBasis;
extern const char* SYM_AlgebraicCurveIntersections;
extern const char* SYM_AlgebraicCurveParametrization;
extern const char* SYM_AlgebraicCurveImplicitization;
extern const char* SYM_WeierstrassForm;
extern const char* SYM_JInvariant;
extern const char* SYM_HyperellipticCurveQ;
extern const char* SYM_HyperellipticForm;
extern const char* SYM_MonodromyGroup;
extern const char* SYM_HomologyBasis;
extern const char* SYM_PeriodMatrix;
extern const char* SYM_SiegelReduce;
extern const char* SYM_SiegelTheta;
extern const char* SYM_AbelMap;
/* NIntegrate region heads (nint_region.c) */
extern const char* SYM_Simplex;
extern const char* SYM_ImplicitRegion;
extern const char* SYM_ParametricRegion;
extern const char* SYM_RegionUnion;
extern const char* SYM_RegionIntersection;
extern const char* SYM_RegionDifference;
extern const char* SYM_Parallelogram;
extern const char* SYM_Parallelepiped;
extern const char* SYM_Tetrahedron;
extern const char* SYM_Hexahedron;
extern const char* SYM_Prism;
extern const char* SYM_Pyramid;
extern const char* SYM_Ellipsoid;
extern const char* SYM_RegionBoundary;
extern const char* SYM_LeafCount;
/* RunProcess options (io/process.c) */
extern const char* SYM_ProcessDirectory;
extern const char* SYM_ProcessEnvironment;
extern const char* SYM_Inherited;

/* Flag the Mathilda-only kernel names as Mathilda` (after intern_mark_all_system). */
void sym_mark_mathilda_context(void);

#endif /* SYM_NAMES_H */
