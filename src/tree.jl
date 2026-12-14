# Composition in a tree, as a nested wiring diagram.
#
# Gluing thousands of blocks in one `oapply` is slow; gluing them in groups, then groups of
# groups, is fast. The grouping is itself an object: a tree whose every node is an
# undirected wiring diagram, with one box per child (a block, or a smaller tree) and
# outer ports for the species its children share with the rest of the model. Substituting
# each child's diagram into its box (Catlab's `ocompose`, the operad's composition) gives
# back the flat diagram of all the blocks (`flat_diagram`); that composing along the tree
# gives the flat composite then follows from the operad algebra's laws, and is also tested.

using Catlab.WiringDiagrams: ocompose
using Catlab.WiringDiagrams.RelationDiagrams: UntypedUnnamedRelationDiagram

"""
    CompositionTree

A nested wiring diagram: `diagram` has one box per child (a `Block`, or a
`CompositionTree`) and an outer port for each species in `ports`, those its children
share with blocks outside it. Built by [`composition_tree`](@ref).
"""
struct CompositionTree
    name::Symbol
    ports::Vector{Symbol}
    diagram::UntypedUnnamedRelationDiagram{Symbol,Symbol}   # what `_diagram` builds (no conversion)
    children::Vector{Union{Block,CompositionTree}}
end

_ports(b::Block) = b.species
_ports(t::CompositionTree) = t.ports
_name(b::Block) = b.name
_name(t::CompositionTree) = t.name

"""
    composition_tree(blocks; batch = 16) -> CompositionTree

The blocks grouped in a tree: consecutive groups of `batch` blocks, each a wiring diagram
whose outer ports are the species that blocks outside the group also use; then groups of
those groups, and so on, until one diagram is left. Order the blocks so that those
sharing species are close.
"""
function composition_tree(blocks::AbstractVector{Block}; batch::Integer = 16)
    uses = Dict{Symbol,Int}()                       # how many blocks use each species
    for b in blocks, s in b.species
        uses[s] = get(uses, s, 0) + 1
    end
    # a node: the child, and how many blocks inside it use each species
    level = Tuple{Union{Block,CompositionTree},Dict{Symbol,Int}}[(b, Dict(s => 1 for s in b.species)) for b in blocks]
    depth = 0
    while length(level) > batch
        depth += 1
        level = map(enumerate(Iterators.partition(level, batch))) do (i, part)
            inside = Dict{Symbol,Int}()
            for (_, d) in part, (s, n) in d
                inside[s] = get(inside, s, 0) + n
            end
            outer = sort([s for (s, n) in inside if n < uses[s]])
            d = _diagram([(_name(c), _ports(c)) for (c, _) in part]; outer)
            (CompositionTree(Symbol(:group_, depth, :_, i), outer, d, [c for (c, _) in part]), inside)
        end
    end
    d = _diagram([(_name(c), _ports(c)) for (c, _) in level])
    return CompositionTree(:composite, Symbol[], d, [c for (c, _) in level])
end

"""The blocks of a tree, in order."""
leaves(t::CompositionTree) = reduce(vcat, [c isa Block ? Block[c] : leaves(c) for c in t.children]; init = Block[])

"""The depth of a tree: 1 for a single diagram of blocks."""
tree_depth(t::CompositionTree) = 1 + maximum((c isa Block ? 0 : tree_depth(c) for c in t.children); init = 0)

"""
    flat_diagram(tree) -> UWD

The tree's diagrams substituted into one another (Catlab's `ocompose`): one box per
block, glued as the tree glues them. Isomorphic to `composition_diagram(leaves(tree))`.
"""
function flat_diagram(t::CompositionTree)
    inner = [c isa Block ? _diagram([(c.name, c.species)]; outer = c.species) : flat_diagram(c) for c in t.children]
    return ocompose(t.diagram, inner)
end

# glue a tree from the bottom: its open net, and for each block under it (in order) the
# maps of its species and transitions into that net. A block's open net has a type that
# depends on its number of legs; each node's nets are narrowed to their common type
# before `oapply`, so that Julia compiles few versions of it.
const _Maps = Vector{Tuple{Vector{Int},Vector{Int}}}
function _glue(t::CompositionTree)
    mine, mymaps = Any[], _Maps[]
    for c in t.children
        if c isa Block
            push!(mine, open_net(c))
            push!(mymaps, [(collect(eachindex(c.species)), collect(eachindex(c.transitions)))])
        else
            cospan, inner = _glue(c)
            push!(mine, cospan)
            push!(mymaps, inner)
        end
    end
    cospan, m = _oapply_maps(t.diagram, identity.(mine))
    return cospan, _Maps([(m[i].S[S], m[i].T[T]) for i in eachindex(mine) for (S, T) in mymaps[i]])
end

"""
    compose(tree; maps = false)

`oapply` along each diagram of the tree, from the leaves up, and return the composite net
(and with `maps`, each block's map into it, in the order of `leaves(tree)`).
"""
function compose(t::CompositionTree; maps::Bool = false)
    blocks = leaves(t)
    _check_types(blocks)
    parameter_values(blocks)
    cospan, inner = _glue(t)
    net = apex(cospan)
    return maps ? (net, [(S = S, T = T) for (S, T) in inner]) : net
end

"""
    compose_tree(blocks; batch = 16, maps = false)

`compose(composition_tree(blocks; batch); maps)`: the blocks composed in a tree, much
quicker than in one `oapply` when there are thousands, and equal to it up to the order of
species and transitions.
"""
compose_tree(blocks::AbstractVector{Block}; batch::Integer = 16, maps::Bool = false) =
    compose(composition_tree(blocks; batch); maps)
