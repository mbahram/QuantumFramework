(* ::Package:: *)

BeginTestSection["QuantumHamiltonianDecapitation"]


(* NOTE: QuantumOperatorQ[h] does not work with Print/VerificationTest due to
   System`Private`HoldValidQ bit not surviving expression copies.
   Use h["ValidQ"] instead — this is a pre-existing framework behavior. *)


(* ========== Ising named constructor on QuantumOperator ========== *)

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    h["ValidQ"],
    True,
    TestID -> "Ising-ReturnsValidQO"
]

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    h["HermitianQ"],
    True,
    TestID -> "Ising-IsHermitian"
]

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    h["ParameterArity"],
    1,
    TestID -> "Ising-HasOneParameter"
]

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    Dimensions[h["MatrixRepresentation"]],
    {4, 4},
    TestID -> "Ising-MatrixIs4x4"
]

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    MatrixQ[h[t -> 0.5]["MatrixRepresentation"]],
    True,
    TestID -> "Ising-EvaluatesAtParameter"
]

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    Head[h],
    QuantumOperator,
    TestID -> "Ising-HeadIsQuantumOperator"
]


(* ========== TransverseIsing named constructor ========== *)

VerificationTest[
    h = QuantumOperator[{"TransverseIsing", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    h["ValidQ"] && h["HermitianQ"],
    True,
    TestID -> "TransverseIsing-ValidAndHermitian"
]

VerificationTest[
    h = QuantumOperator[{"TransverseIsing", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    h["ParameterArity"],
    1,
    TestID -> "TransverseIsing-HasOneParameter"
]

VerificationTest[
    h = QuantumOperator[{"TransverseIsing", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    Dimensions[h["MatrixRepresentation"]],
    {4, 4},
    TestID -> "TransverseIsing-MatrixIs4x4"
]


(* ========== Deprecation shim ========== *)

VerificationTest[
    qo = QuantumHamiltonianOperator[PauliMatrix[3], {s, 0, 1}];
    qo["ValidQ"],
    True,
    {QuantumHamiltonianOperator::deprecated},
    TestID -> "Deprecation-BasicReturnsValidQO"
]

VerificationTest[
    qo = QuantumHamiltonianOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {s, 0, 1}, {1, 2}];
    qo["ValidQ"],
    True,
    {QuantumHamiltonianOperator::deprecated},
    TestID -> "Deprecation-IsingForwards"
]

VerificationTest[
    qo = QuantumHamiltonianOperator[{"TransverseIsing", {{1, 0.5}, {0.5, 1}}}, {s, 0, 1}, {1, 2}];
    qo["ValidQ"],
    True,
    {QuantumHamiltonianOperator::deprecated},
    TestID -> "Deprecation-TransverseIsingForwards"
]

VerificationTest[
    op = QuantumOperator["X"];
    qo = QuantumHamiltonianOperator[op];
    Head[qo],
    QuantumOperator,
    {QuantumHamiltonianOperator::deprecated},
    TestID -> "Deprecation-BareQOUnwraps"
]

VerificationTest[
    qo = QuantumHamiltonianOperator[PauliMatrix[1] -> PauliMatrix[3], {s, 0, 1}];
    qo["ValidQ"],
    True,
    {QuantumHamiltonianOperator::deprecated},
    TestID -> "Deprecation-RuleFormForwards"
]


(* ========== Existing QO parametric features still work ========== *)

VerificationTest[
    h = QuantumOperator[{"Ising", {{1, 0.5}, {0.5, 1}}}, {t, 0, 1}, {1, 2}];
    MatchQ[h["EigenvaluePlot"], _Graphics | _Legended],
    True,
    TestID -> "Ising-EigenvaluePlotWorks"
]


EndTestSection[]
