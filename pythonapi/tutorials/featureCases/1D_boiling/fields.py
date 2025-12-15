import foamForNuclear as ffn
import foamForNuclear.boundaryConditions as bc

def build_fields(region="fluidRegion"):
    Tliquid = ffn.fields.Tliquid(internalField=652.15, region=region)
    Tliquid.set_boundary_condition("inlet", bc.FixedValue(Tliquid.internalField))
    Tliquid.set_boundary_condition("outlet", bc.ZeroGradient())

    Tstructure = ffn.fields.Tstructure(internalField=652.15, region=region)
    Tstructure.set_boundary_condition("inlet", bc.FixedValue(Tliquid.internalField))
    Tstructure.set_boundary_condition("outlet", bc.ZeroGradient())

    Tvapour = ffn.fields.Tvapour(internalField=652.15, region=region)
    Tvapour.set_boundary_condition("inlet", bc.ZeroGradient())
    Tvapour.set_boundary_condition("outlet", bc.ZeroGradient())

    Uliquid = ffn.fields.Uliquid(internalField=ffn.Vector(0, 0, 1), region=region)
    Uliquid.set_boundary_condition("inlet", bc.ZeroGradient())
    Uliquid.set_boundary_condition("outlet", bc.ZeroGradient())

    Uvapour = ffn.fields.Uvapour(internalField=ffn.Vector(0, 0, 1), region=region)
    Uvapour.set_boundary_condition("inlet", bc.ZeroGradient())
    Uvapour.set_boundary_condition("outlet", bc.ZeroGradient())

    alphaLiquid = ffn.fields.alphaLiquid(internalField=1, region=region)
    alphaLiquid.set_boundary_condition("inlet", bc.Calculated(alphaLiquid.internalField))
    alphaLiquid.set_boundary_condition("outlet", bc.Calculated(alphaLiquid.internalField))

    alphaVapour = ffn.fields.alphaVapour(internalField=0, region=region)
    alphaVapour.set_boundary_condition("inlet", bc.ZeroGradient())
    alphaVapour.set_boundary_condition("outlet", bc.ZeroGradient())

    p = ffn.fields.p(internalField=1e5, region=region)
    p.set_boundary_condition("inlet", bc.Calculated(p.internalField))
    p.set_boundary_condition("outlet", bc.Calculated(p.internalField))

    p_rgh = ffn.fields.p_rgh(internalField=1e5, region=region)
    p_rgh.set_boundary_condition("inlet", bc.FixedValue(1.4e5))
    p_rgh.set_boundary_condition("outlet", bc.FixedValue(p_rgh.internalField))

    return [Tliquid, Tvapour, Uliquid, Uvapour, alphaLiquid, alphaVapour, p, p_rgh]