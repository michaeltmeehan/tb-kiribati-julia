
module DoddExtendedStates

# Epidemiological compartments
const S = 1
const E0 = 2
const E1 = 3
const L0 = 4
const L1 = 5
const I0SP = 6
const I0SN = 7
const I0EP = 8
const I1SP = 9
const I1SN = 10
const I1EP = 11
const T = 12
const R = 13

# Cumulative event counters
const CumPrimaryInfections = 14
const CumReinfections = 15
const CumFastProgression = 16
const CumSlowProgression = 17
const CumRelapse = 18
const CumTreatmentInitiation = 19
const CumTreatmentCompletion = 20
const CumUntreatedTBDeaths = 21
const CumTreatmentTBDeaths = 22
const CumSelfCure = 23
const CumNewSP = 24
const CumNewSN = 25
const CumNewEP = 26
const CumRecurrentSP = 27
const CumRecurrentSN = 28
const CumRecurrentEP = 29

# Incidence by disease presentation
const CumIncidenceSP = 30
const CumIncidenceSN = 31
const CumIncidenceEP = 32

# Untreated TB deaths by presentation
const CumUntreatedDeathsSP = 33
const CumUntreatedDeathsSN = 34
const CumUntreatedDeathsEP = 35

# Self-cure by presentation
const CumSelfCureSP = 36
const CumSelfCureSN = 37
const CumSelfCureEP = 38

end

const DE = DoddExtendedStates


struct DoddExtendedTBModel
    layout::StateLayout
    contact::Matrix{Float64}
    infectiousness::Vector{Float64}
    presentation::Matrix{Float64}
    reinfection::Bool
end


function DoddExtendedTBModel(
    contact::AbstractMatrix,
    presentation::AbstractMatrix;
    reinfection::Bool=true,
)
    # -------------------------------------------------------
    # Contact matrix and infectiousness
    # -------------------------------------------------------

    contact_matrix = normalise_model_contacts(contact)
    nages = size(contact_matrix, 1)

    infectiousness = adult_infectiousness(nages)

    # -------------------------------------------------------
    # Disease presentation probabilities
    # -------------------------------------------------------

    size(presentation) == (nages, 3) ||
        throw(DimensionMismatch(
            "Presentation must have size ($nages, 3)"
        ))

    P = Matrix{Float64}(presentation)

    all(x -> isfinite(x) && x >= 0, P) ||
        throw(ArgumentError(
            "Presentation probabilities must be finite and nonnegative"
        ))

    all(
        a -> isapprox(
            sum(@view P[a, :]),
            1.0;
            atol=1e-10,
        ),
        1:nages,
    ) || throw(ArgumentError(
        "Presentation probabilities must sum to one for every age"
    ))

    # -------------------------------------------------------
    # Model construction
    # -------------------------------------------------------

    nepi = DE.R
    nstates_total = DE.CumSelfCureEP
    ncum = nstates_total - nepi

    @assert nepi == 13
    @assert ncum == 25

    return DoddExtendedTBModel(
        StateLayout(nepi, ncum, nages),
        contact_matrix,
        infectiousness,
        P,
        reinfection,
    )
end


state_layout(model::DoddExtendedTBModel) = model.layout


const EXTENDED_AGE_BREAKS = [
    0, 5, 15, 25, 35, 45, 55, 65, 96
]

const EXTENDED_AGE_LABELS = [
    "0-4", "5-14", "15-24", "25-34",
    "35-44", "45-54", "55-64", "65+"
]


"""
Expand observed presentation counts into age-specific
onset probabilities.

Columns are:
    new_sp, new_sn, new_ep
"""
function extended_presentation(
    counts::AbstractMatrix;
    age_breaks=EXTENDED_AGE_BREAKS,
    nages::Integer=96,
)
    breaks = Int.(age_breaks)
    C = Matrix{Float64}(counts)

    size(C) == (length(breaks) - 1, 3) ||
        throw(DimensionMismatch("Invalid count dimensions"))

    first(breaks) == 0 && last(breaks) == nages ||
        throw(ArgumentError("Invalid age breaks"))

    all(diff(breaks) .> 0) ||
        throw(ArgumentError("Age breaks must increase"))

    all(x -> isfinite(x) && x >= 0, C) ||
        throw(ArgumentError("Invalid presentation counts"))

    totals = vec(sum(C; dims=2))

    all(totals .> 0) ||
        throw(ArgumentError("Empty presentation group"))

    fractions = C ./ totals
    presentation = zeros(Float64, nages, 3)

    for a in 1:nages
        age = a - 1
        group = searchsortedlast(breaks, age)

        @views presentation[a, :] .=
            fractions[group, :]
    end

    return presentation
end


"""
    kiribati_presentation(rows; years=2007:2012, nages=96)

Construct the age-specific presentation matrix from already loaded WHO rows.
"""
function kiribati_presentation(
    rows;
    years=2007:2012,
    nages::Integer=96,
)
    selected_years = Set(Int.(collect(years)))
    selected_rows = filter(r -> Int(r.year) in selected_years, rows)

    categories = Dict(
        "new_sp" => 1,
        "new_sn" => 2,
        "new_ep" => 3,
    )

    counts = zeros(Int, length(EXTENDED_AGE_LABELS), 3)

    for row in selected_rows
        haskey(categories, row.who_category) || continue

        group = findfirst(
            ==(row.age_group),
            EXTENDED_AGE_LABELS,
        )

        isnothing(group) &&
            throw(ArgumentError(
                "Unexpected age group $(row.age_group)"
            ))

        k = categories[row.who_category]
        counts[group, k] += row.cases
    end

    presentation = extended_presentation(
        counts;
        nages=nages,
    )

    return (
        presentation=presentation,
        counts=counts,
        age_breaks=EXTENDED_AGE_BREAKS,
        age_labels=EXTENDED_AGE_LABELS,
    )
end
