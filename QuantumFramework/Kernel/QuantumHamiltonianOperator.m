Package["Wolfram`QuantumFramework`"]

PackageExport["QuantumHamiltonianOperator"]

PackageScope["QuantumHamiltonianOperatorQ"]


QuantumHamiltonianOperator::deprecated =
    "QuantumHamiltonianOperator is deprecated. Use QuantumOperator with \"ParameterSpec\" option instead.";


(* predicate: always False now *)

QuantumHamiltonianOperatorQ[___] := False


(* Named forms pass through to QuantumOperator *)

QuantumHamiltonianOperator[name : {"Ising" | "TransverseIsing", ___},
    spec : {_Symbol, _, _}, args___] := (
    Message[QuantumHamiltonianOperator::deprecated];
    QuantumOperator[name, spec, args]
)

(* Rule form: H_i -> H_f as linear interpolation *)

QuantumHamiltonianOperator[initialMatrix_ -> finalMatrix_,
    {parameter_Symbol, initialParameter_, finalParameter_}, args___] := (
    Message[QuantumHamiltonianOperator::deprecated];
    QuantumOperator[
        ((finalParameter - parameter) / (finalParameter - initialParameter)) * initialMatrix +
        ((parameter - initialParameter) / (finalParameter - initialParameter)) * finalMatrix,
        args,
        "ParameterSpec" -> {parameter, initialParameter, finalParameter}
    ]
)

(* Basic form: matrix + parameter spec *)

QuantumHamiltonianOperator[args__, spec : {_Symbol, _, _}] := (
    Message[QuantumHamiltonianOperator::deprecated];
    QuantumOperator[args, "ParameterSpec" -> spec]
)

(* Bare QuantumOperator wrapper — just unwrap *)

QuantumHamiltonianOperator[op_ ? QuantumOperatorQ] := (
    Message[QuantumHamiltonianOperator::deprecated];
    op
)

(* Catch-all *)

QuantumHamiltonianOperator[args___] := (
    Message[QuantumHamiltonianOperator::deprecated];
    QuantumOperator[args]
)
