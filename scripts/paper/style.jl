# Shared publication style for the PoroWave paper figures (Computers and Geotechnics; Elsevier column widths).
using CairoMakie, LaTeXStrings, MathTeXEngine

const MM = 72 / 25.4                                   # PDF points per mm (saved with pt_per_unit = 1)
const SINGLE, ONEHALF, DOUBLE = 90MM, 140MM, 190MM
const C = (blue = colorant"#000080", orange = colorant"#C00000", green = colorant"#009E73",
           purple = colorant"#CC79A7", yellow = colorant"#E69F00", sky = colorant"#56B4E9",
           black = colorant"#000000", grey = RGBf(0.45, 0.45, 0.45))
const LINERGREY = RGBf(0.62, 0.62, 0.62)

const THEME = Theme(
    fonts = (; regular = texfont(), bold = texfont(:bold), italic = texfont(:italic)),
    fontsize = 8, figure_padding = (2, 6, 2, 2),
    Axis = (xlabelsize = 8, ylabelsize = 8, xticklabelsize = 7, yticklabelsize = 7,
            xtickalign = 1, ytickalign = 1, xticksmirrored = true, yticksmirrored = true,
            xminortickalign = 1, yminortickalign = 1, xgridvisible = false, ygridvisible = false, spinewidth = 0.6,
            xtickwidth = 0.6, ytickwidth = 0.6, xticksize = 3, yticksize = 3,
            xminortickwidth = 0.5, yminortickwidth = 0.5, xminorticksize = 1.6, yminorticksize = 1.6,
            xlabelpadding = 2, ylabelpadding = 3, titlevisible = false),
    Colorbar = (labelsize = 8, ticklabelsize = 7, ticksize = 2.5, tickwidth = 0.5, spinewidth = 0.5, size = 6,
                ticklabelpad = 2, labelpadding = 2),
    Legend = (framevisible = false, labelsize = 7, patchsize = (13, 6), rowgap = 0, colgap = 6, padding = (0, 0, 0, 0)),
    ScatterLines = (linewidth = 1.0, markersize = 5, strokewidth = 0.8), Lines = (linewidth = 1.0,),
)

panel!(ax, s; color = :black) = text!(ax, 0.02, 0.98; text = "($s)", space = :relative, align = (:left, :top), fontsize = 8, color)

function savefig(fig, outdir, name)
    mkpath(joinpath(outdir, "png"))
    save(joinpath(outdir, name * ".pdf"), fig; pt_per_unit = 1)
    save(joinpath(outdir, "png", name * ".png"), fig; px_per_unit = 220 / 72)
    println("wrote ", name)
end
