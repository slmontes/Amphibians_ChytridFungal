"""
    Briggs2010Data

Loaders for the Briggs, Knapp & Vredenburg (2010) data bundled in `data/briggs2010/` (see
the README there): the parameters from the figure legends, and the Fig. 2B and 2C curves
extracted from the PDF. Shared by the tests and the vignette so that both read the paper the
same way.
"""
module Briggs2010Data

using TOML

export DATA_DIR, briggs2010, briggs2010_fig2b, briggs2010_fig2c

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))

"""Briggs et al. (2010) parameters as a `Dict` (keys as in `data/briggs2010/parameters.toml`)."""
briggs2010() = TOML.parsefile(joinpath(DATA_DIR, "briggs2010", "parameters.toml"))

"""
    briggs2010_fig2b() -> (f, ν)

Points on the λ contours of Briggs et al. (2010) Fig. 2B (levels −0.15, 0, 0.15, 0.3, 0.45),
digitised from the raster figure (see `data/briggs2010/README.md`). Which contour a point
lies on is not recorded.
"""
function briggs2010_fig2b()
    rows = _csv_rows_nocomment(joinpath(DATA_DIR, "briggs2010", "fig2b_digitised.csv"))
    return (f = [parse(Float64, r[1]) for r in rows], ν = [parse(Float64, r[2]) for r in rows])
end

"""
    briggs2010_fig2c() -> (λ = (N, value), days = (N, value))

The two curves of Briggs et al. (2010) Fig. 2C, extracted from the vector paths of the
published PDF (see `data/briggs2010/README.md`): the Bd growth rate λ (day⁻¹) and the
days to reach Smax, against the number of frogs N.
"""
function briggs2010_fig2c()
    rows = _csv_rows_nocomment(joinpath(DATA_DIR, "briggs2010", "fig2c_extracted.csv"))
    pick(c) = (N = [parse(Float64, r[2]) for r in rows if r[1] == c],
               value = [parse(Float64, r[3]) for r in rows if r[1] == c])
    return (λ = pick("lambda"), days = pick("days"))
end

# CSV rows after `#` comment lines and the header line
function _csv_rows_nocomment(path)
    lines = filter(l -> !isempty(l) && !startswith(l, "#"), strip.(readlines(path)))
    return [split(l, ',') for l in lines[2:end]]
end

end # module
