# src/data/contacts.jl

"""
    validate_contact_matrix(matrix; nages=nothing)

Validate the dimensions and entries of a contact matrix.
"""
function validate_contact_matrix(
    matrix::AbstractMatrix;
    nages::Union{Nothing,Int} = nothing,
)
    nrows, ncols = size(matrix)

    nrows == ncols ||
        throw(DimensionMismatch(
            "Contact matrix must be square"
        ))

    nrows > 0 ||
        throw(ArgumentError(
            "Contact matrix must not be empty"
        ))

    if !isnothing(nages)
        nrows == nages ||
            throw(DimensionMismatch(
                "Expected a $nages × $nages contact matrix"
            ))
    end

    all(x -> isfinite(x) && x >= 0, matrix) ||
        throw(ArgumentError(
            "Contact matrix must contain finite, nonnegative values"
        ))

    return nothing
end
