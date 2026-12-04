# [Serialization](@id dev_serialization)
This document summarizes the serialization efforts of OSCAR, how it works, and what our long-term vision is.
[Serialization](https://en.wikipedia.org/wiki/Serialization) broadly speaking
is the process of reading and writing data. There are many reasons for this
feature in OSCAR, but the main reason is communication on mathematics by
mathematicians.

We implement our serialization in accordance with the [MaRDI](https://www.mardi4nfdi.de/about/mission) file format specification developed by Della Vecchia, Joswig and Lorenz [D-VJL24*1](@cite).
In particular, we use a JSON extension to serialize data.


## How it works
The mechanism for saving and loading is very simple. It is implemented via two
methods `save` and `load`, and works in the following manner:
```julia-repl
julia> save("/tmp/fourtitwo.mrdi", 42);

julia> load("/tmp/fourtitwo.mrdi")
42

```
The filename hints to the MaRDI file format [D-VJL24*1](@cite), which employs JSON.  The file looks as follows:
```json
{
  "_ns": {
    "Oscar": [
      "https://github.com/oscar-system/Oscar.jl",
      "0.14.0-DEV-8fe2abbe39890a7d3324adcba7f91812119c586a"
    ]
  },
  "_type": "Base.Int",
  "data": "42"
}
```
It contains the precise version of OSCAR used for this serialization.
The content is "42", it represents a `Base.Int`, according to the `_type` field.


## Implementation
To list and describe all implementations and encodings of all types in OSCAR
is not a possible feat due to the arbitrarily deep and nested type structures
available in OSCAR, we point any developer looking to understand the encodings
of certain types to the OSCAR source code. All files for serialization can be
found in the folder `src/Serialization`. The convention of the files there
follows the overall structure of OSCAR, i.e. the file
`src/Serialization/PolyhedralGeometry.jl` contains functions for
serializing objects of the polyhedral geometry section.

We include a basic example of the encoding for a `QQPolyRingElem` so one can get a taste
before delving into the source code. Here we store the polynomial `x^3 + 2x + 1//2`.
The encoding for polynomials is to store a list of tuples, where each entry in the
list represents a term of the polynomial and where the first entry of the tuple is
the exponent and the second entry is the coefficient. Here we serialize a univariate
polynomial so the first entries are always integers, in general this may be an array
of integers. The coefficients here are elements of `QQ` however in general
the coefficients themselves may be described as polynomials of the generators
of some field extension, i.e. the second entry may again be a list of tuples and so on.
The nested structure of the coefficient will depend on the description of the field
extension.


```json
{
  "_ns": {
    "Oscar": [
      "https://github.com/oscar-system/Oscar.jl",
      "1.1.0-DEV-6f7e717c759f5fc281b64f665c28f58578013c21"
    ]
  },
  "_refs": {
    "e6c5972c-4052-4408-a408-0f4f11f21e49": {
      "_type": "PolyRing",
      "data": {
        "base_ring": {
          "_type": "QQField"
        },
        "symbols": [
          "x"
        ]
      }
    }
  },
  "_type": {
    "name": "PolyRingElem",
    "params": "e6c5972c-4052-4408-a408-0f4f11f21e49"
  },
  "data": [  [      "0",      "1//2"    ],
	     [      "1",      "2"       ],
	     [      "3",      "1"       ]  ]
}

```

When trying to understand an encoding of a particular type in OSCAR it is always
best to make a minimal example and store it. Then use a pretty printer to format
the JSON, and have it close by while going through the source code.

### Description of the saving and loading mechanisms

We require that any types serialized through OSCAR are registered using
[`@register_serialization_type`](@ref).
This is to ensure user safety during the load process by avoiding code
evaluation.

```@docs
@register_serialization_type
```

There are three pairs of saving and loading functions that are used
during serialization:
1. `save_typed_object`, `load_typed_object`
2. `save_type_and_params`, `load_type_and_params`
3. `save_object`, `load_object`


#### `save_type_object` / `load_type_object`

These functions should not be touched, they are high level
functions and are used to (de)serialize the object with its
type information as well as its data. The data and type nodes are
set in `save_typed_object` resulting in a "data branch" and "type branch".


#### `save_type_and_params` / `load_type_and_params`

The serialization mechanism stores data in the format of a tree, with the
exception that some nodes may point to a shared reference. The "data branch"
is anything that is a child node of a data node, whereas the "type branch" is
any information that is stored in a node that is a child of a type node.

These functions should also not be touched, however they expect an implementation
of `type_and_params` whenever saving a type `T`. By default `type_and_params` will return
`nothing`. The `type_and_params` function does a shallow pass through an `obj` of type
`T` gathering the necessary parameters for serializing `obj`.
In most cases these parameters are the parameters of the `obj` that uses references.
For example if `obj` is of type `RingElem` than it is expected that `type_and_params`
should contain at least `parent(obj)`.

#### `type_and_params` / `TypeAndParams`

Many mathematical objects can only be interpreted in context. A polynomial
without its ring, a group element without its group, a module element without
its module — none of these can be reconstructed from their data alone. The
`type_and_params` mechanism is how that context is captured and stored.

`type_and_params` is a function you implement for your type. It returns a
`TypeAndParams` object describing the contextual parameters needed to reconstruct
an object (parent ring, base field, ambient space, etc.). These parameters are
stored in the `_type` branch of the serialized file, not in `data`, and objects
with a reference are stored as shared `_refs` entries, so a context is only
written once per file. They are passed to `load_object` as the second argument,
whose signature should match the shape of the parameters:

| `type_and_params` return | `load_object` signature |
|---|---|
| `TypeAndParams(T, nothing)` | `load_object(s, ::Type{<:T})` |
| `TypeAndParams(T, parent_obj)` | `load_object(s, tp::TypeAndParams{T, ParentType})` |
| `TypeAndParams(T, :a=>x, :b=>y)` | `load_object(s, tp::TypeAndParams{T, <:Tuple{Vararg{Pair}}})` |

**When the default is enough:** For a singleton type like `ZZRing` that
needs no context, the default implementation returning `nothing` is sufficient.

**Single-parameter case:** For a type that lives over a single parent object,
return a `TypeAndParams` with that parent as the sole parameter. For example
`FracField` lives over its `base_ring`:
```julia
type_and_params(R::T) where T <: FracField = TypeAndParams(T, base_ring(R))
```

The corresponding `load_object` receives the deserialized base ring through
the `TypeAndParams` argument:
```julia
function load_object(s::DeserializerState, tp::TypeAndParams{<:FracField, <:Ring})
  fraction_field(params(tp), cached=false)
end
```
Here `params(tp)` returns the deserialized base ring.

**Named-pair case:** For types that need multiple distinct contextual objects
use keyword pairs. For example `MPolyLocalizedRingHom` (a ring homomorphism
between localized rings) needs both domain and codomain:
```julia
type_and_params(phi::T) where {T <: MPolyLocalizedRingHom} = TypeAndParams(
  T,
  :domain   => domain(phi),
  :codomain => codomain(phi),
  :restricted_map_params => type_and_params(restricted_map(phi))
)
```

`load_object` then dispatches on `Tuple{Vararg{Pair}}` and accesses
named parameters via `tp[:key]`:
```julia
function load_object(s::DeserializerState,
                     tp::TypeAndParams{<:MPolyLocalizedRingHom, <:Tuple{Vararg{Pair}}})
  D = tp[:domain]
  C = tp[:codomain]
  restricted_map = load_object(s, tp[:restricted_map_params])
  return hom(D, C, restricted_map)
end
```

The rule: only include parameters in `type_and_params` that `load_object` actually
needs for dispatch or reconstruction. If a type can be determined from a fixed
concrete type at load time, it does not need to be in `type_and_params`.

```@docs
TypeAndParams
```

!!! note "Previous convention"
    Code written for the previous convention, `load_object(s, ::Type{<:T}, params)`
    with a `Dict{Symbol, Any}` for named parameters and a `Type` for type-only
    parameters, keeps working: such methods are found when no method for the
    `TypeAndParams` exists, and calls of the form `load_object(s, T, params)` are
    translated. New code should use `TypeAndParams`.

#### `save_object` / `load_object`

These functions should be the first functions to be overloaded when
implementing the serialization of a new type.
The functions `save_data_dict` and `save_data_array` are helper functions
that structure the serialization.
The examples below show how to use them to structure data
as an array or dict. Each nested call to `save_data_dict` or `save_data_array`
should be called with a key that can be passed as the second parameter.

##### Examples

###### Example 1
```julia
function save_object(s::SerializerState, obj::NewType)
  save_data_array(s) do
    save_object(s, obj.1)
    save_object(s, obj.2)
    save_data_dict(s) do
      save_object(s, obj.3, :key1)
      save_object(s, obj.4, :key2)
    end
  end
end
```

This will result in a data format that looks like this.
```json
[
  obj.1,
  obj.2,
  {
    "key1": obj.3,
    "key2": obj.4
  }
]
```

With the corresponding loading function similar to this.

```julia
function load_object(s::DeserializerState, ::Type{<:NewType})
  (obj1, obj2, obj3_4) = load_array_node(s) do i
    if i == 3
      obj3 = load_object(s, Obj3Type, :key1)
      obj4 = load_object(s, Obj4Type, :key2)
      return OtherType(obj3, obj4)
    elseif i == 1
      load_object(s, Obj1Type)
    else
      load_object(s, Obj2Type)
    end
  end
  return NewType(obj1, obj2, obj3_4)
end
```

The callback passed to `load_array_node` receives only the index `i` of the
current entry; the entry itself is available as `s.obj` (callbacks of
`load_node` take no arguments). Entries that are `null` in the file are
returned as `nothing` without calling the callback. The result is a vector whose
element type is the narrowest common type of the loaded entries; pass
`entry_type=T` to get a `Vector{T}`.

##### Example 2
```julia
# Wrong: type information buried in data
function save_object(s::SerializerState, obj::NewType)
  save_data_dict(s) do
    save_typed_object(s, obj.field, :field)  # do not do this
  end
end

# Correct: type information goes through type_and_params
type_and_params(obj::NewType) = TypeAndParams(typeof(obj), :field => type_and_params(obj.field))

The corresponding loading function would look something like this.
```julia
function load_object(s::DeserializerState, tp::TypeAndParams{<:NewType, <:Tuple})
   p = params(tp)
   obj1 = load_object(s, TypeAndParams(Obj1Type, p[1]), :key1)

   (obj3, obj4) = load_array_node(s, :key2) do i
     if i == 1
       load_object(s, TypeAndParams(Obj3Type, p[2]))
     else
       load_typed_object(s)
     end
   end
   return NewType(obj1, OtherType(obj3, obj4))
 end
```

This is ok
```julia
function save_object(s::SerializerState, obj::NewType)
  save_object(s, obj.1)
end
```

While this will throw an error
```julia
function save_object(s::SerializerState, obj::NewType)
  save_object(s, obj.1, :key)
end
```

If you need a key, wrap in `save_data_dict`:
```julia
function save_object(s::SerializerState, obj::NewType)
  save_data_dict(s) do
    save_object(s, obj.1, :key)
  end
end

function load_object(s::DeserializerState, ::Type{<:NewType})
  load_node(s, :key) do
    info = do_something(s.obj)

    if info
      load_object(s, OtherType)
    else
      load_object(s, AnotherType)
    end
  end
end
```

Note for now `save_typed_object` must be wrapped in either a `save_data_array` or
`save_data_dict`. Otherwise you will get a key override error.

### Registering types in other packages

Besides defining methods, `@register_serialization_type` adds the type to
global tables of OSCAR. Changes to these tables made while a package is
precompiled are lost, so in a package depending on OSCAR, calling the macro at
the top level leads to a `KeyError` on `save` in later sessions.
Instead, call it from the package's `__init__` function:

```julia
function __init__()
  # evaluating into a closed module breaks precompilation of dependent packages
  if ccall(:jl_generating_output, Cint, ()) == 0 # `!Base.generating_output()` on Julia ≥ 1.11
    @eval @register_serialization_type MyType
    @eval @register_serialization_type MyParentType uses_id
  end
end
```

### Serializers

The code for the different types of serializers and their states is found in the
`serializers.jl` file. The abstract type hierarchy is:

```
OscarSerializer
├── JSONSerializer        # default; single JSON file with inline _refs
├── IPCSerializer         # inter-process communication; no refs written
└── MultiFileSerializer
    ├── LPSerializer      # LinearProgram + external .lp file
    └── MultiFileRefSerializer  # one file per ref object, prefix-based naming
```

#### JSONSerializer

The default serializer. Writes a single `.mrdi` JSON file. Referenced objects
(parent rings, coefficient fields, etc.) are inlined under the `_refs` key and
resolved by UUID during load.

```julia
JSONSerializer()                         # serialize_refs=true (default)
JSONSerializer(serialize_refs=false)     # omit _refs; caller must pre-load them
```

When `serialize_refs = false` it is the caller's responsibility to ensure that
any UUID references in the file are already in `global_serializer_state` before
calling `load`. This is useful for storing many objects that share a large parent
without duplicating it: serialize the parent once (with its id), then serialize
the children with `serialize_refs=false`.

#### IPCSerializer

Equivalent to `JSONSerializer(serialize_refs=false)` at present. Reserved for
future optimised representation for inter-process communication (IPC).

#### LPSerializer

Handles `LinearProgram{QQFieldElem}` by writing the LP data to an external file
in the standard LP file format (`.lp`) and storing only the filename in the
`.mrdi` JSON. The `basepath` field is used as the filename prefix for the `.lp`
file.

```julia
LPSerializer(basepath::String)
```

The `.mrdi` and `.lp` files are separate; both must be kept together and the
same `LPSerializer(basepath)` must be passed to both `save` and `load`.

```julia
ser = Oscar.Serialization.LPSerializer("/data/project/lp")
save("/data/project/lp.mrdi", lp; serializer=ser)
load("/data/project/lp.mrdi"; serializer=ser)
# also creates: /data/project/lp-<objectid>.lp
```

#### MultiFileRefSerializer

Writes `<prefix>.mrdi` for the root object and one `<prefix>_<UUID>.mrdi` (or
`<prefix>_<UUID>.mrdi.gz` with `compression=:gzip`) file per referenced object,
all flat in the same directory. The path argument is used as a prefix verbatim
(no extension stripping): `save("my_data", obj; serializer=MultiFileRefSerializer())`
creates `my_data.mrdi` and `my_data_<UUID>.mrdi`.

```julia
MultiFileRefSerializer()                    # basepath resolved at save time
MultiFileRefSerializer(basepath::String)    # explicit stem path
MultiFileRefSerializer(basepath, compression)  # with compression (internal use)
```

`_ref_files` in the main file lists ref basenames in leaf-first (dependency) order
so `deserializer_open` can load them in the correct sequence without requiring a
separate topological sort.

On load, `deserializer_open` opens each ref file before deserializing the main file.
Files ending in `.gz` are decompressed automatically via `GzipDecompressorStream`.


### Testing

Every type that supports serialization should have a round trip test in
`test/Serialization/` (or in the `test` folder of the corresponding
experimental package). These tests use the helper `test_save_load_roundtrip`,
which is defined in `test/Serialization/setup_tests.jl` and hence available
in all test files of that directory.

```julia
@testset "Univariate Polynomial" begin
  mktempdir() do path
    R, z = polynomial_ring(QQ, :z)
    p = z^2 + 2 * z + 3

    test_save_load_roundtrip(path, p) do loaded
      @test loaded == p
    end

    test_save_load_roundtrip(path, p; params=R) do loaded
      @test loaded == p
    end
  end
end
```

The call `test_save_load_roundtrip(func, path, original; kw...)` saves
`original` to a file in the directory `path` and loads it again in several
ways: from a file, from a file written without references, from an `IOBuffer`,
and from an `IOBuffer` with the type passed to `load`. Each time it tests that
the loaded object has the same type as `original` and then calls
`func(loaded)`, which is where the tests specific to the type belong, written
with `@test` as usual. Afterwards the object is loaded twice more after
calling `Oscar.reset_global_serializer_state()`, and the file is validated
against the `mrdi` schema.

The following keyword arguments are supported, any other keyword argument is
passed on to both `save` and `load`.

- `params`: passed on to `load`, use this to test loading into a given
  parent, see the example above. Note that testing `parent(loaded) === R`
  there would be trivially satisfied, with or without `params`, since the
  parent is stored by its id, see below.
- `serializer`: the serializer to use, by default `JSONSerializer()`. For the
  multi file serializers only the first of the loads listed above is done.
- `check_func`: a function that takes the loaded object and returns a `Bool`,
  see below.

#### `check_func`

During the loads that call `func` the global serializer state still knows
`original`, so whenever `original` is stored as a reference, which is the
case for all types registered with `uses_id`, these loads return `original`
itself and not a new object. Tests in `func` that compare `loaded` with
`original` are then trivially satisfied, and they cannot detect data that is
missing from the file.

In contrast, `check_func` is called exactly once, at the very end, on the
object from the last load. That load happens after the global serializer
state has been reset and with `params=Oscar.type_and_params(original)`, so the
object itself has been rebuilt from the contents of the file. Its parameters
are not rebuilt, they are taken from `original`: for example the elements of a
loaded vector of polynomials have the polynomial ring of `original` as their
parent, both in `func` and in `check_func`. Hence neither of the two functions
can test how parents are reconstructed from a file.

One can still test the reconstruction of a parent by doing a round trip with
the parent itself as the only top-level object and verifying some of its
invariants in `check_func`. In that case `func` is still of no use, since it
only ever sees `original`.

Note that unlike `func`, the function `check_func` must not contain any
`@test`, its return value is tested instead.

A typical use is to check whether attributes were stored:

```julia
is_abelian(L) # call a function that stores an attribute
test_save_load_roundtrip(
  path, L; with_attrs=true,
  check_func=loaded -> has_attribute(loaded, :is_abelian),
) do loaded
  # nothing to test here, since `loaded === L`
end
```

### Upgrades

All upgrade scripts can be found in the `src/Serialization/Upgrades` folder.
The mechanics of upgrading are found in the `main.jl` file where the
[`Oscar.Serialization.upgrade`](@ref) function provides the core functionality. Upgrading
is triggered during [`load`](@ref) when the version of the file format
to be loaded is older than the current OSCAR version.

```@docs
Oscar.Serialization.upgrade
Oscar.Serialization.upgrade_data
```

#### Upgrade Scripts

All upgrade scripts should be contained in a file named after the version
they upgrade to. For example a script that upgrades to OSCAR version 0.13.0
should be named `0.13.0.jl`.
There is also the possibility to have multiple upgrade scripts per version, to accommodate
files serialized with DEV versions.
In this case the first one is named `1.6.0.jl` and further ones `1.6.0+1.jl`,
`1.6.0+2.jl`, and so on.
Upgrades are applied in the order of the versions given to `UpgradeScript`.
That is, each upgrade script can assume that its input data have the format that is defined by the upgrade scripts with smaller version numbers.

Test examples for each upgrade script should be added to the repository
<https://github.com/oscar-system/serialization-upgrade-tests>.
For each type whose serialization format has changed in the current OSCAR
version, add a file obtained by serializing an object of this type with the
*previous* OSCAR version, such that the upgrade script for the current version
has to modify the contents in order to load the object.

In order to achieve that the new test examples get included in the CI tests,
update the variable `commit_hash` in the file
`test/Serialization/upgrades/setup_tests.jl` of the OSCAR repository.
The value must be the hash of the merge commit that adds the new example to the master branch of the serialization-upgrade-tests repository.

##### Writing an Upgrade Script

An upgrade script is an `UpgradeScript` pushed into `upgrade_scripts_set`. Its
function receives an `UpgradeState` and a `dict::AbstractDict{Symbol, Any}`,
and returns the (possibly modified) dict. It is called on the top-level dict,
which also contains `:_refs`, `:_ns` and `:id`, and then on each entry of `:_refs`.


##### Writing an Upgrade Script

An upgrade script is a function pushed into `upgrade_scripts_set`. It receives
an `UpgradeState` and a `dict::AbstractDict{Symbol, Any}` representing a single
serialized object node, and returns the (possibly modified) dict.

The dict has the structure:
```
:_type => ...   # type info (name string or dict with :name/:params)
:data  => ...   # the serialized data
```

The typical structure of an upgrade function is:

```julia
push!(upgrade_scripts_set, UpgradeScript(
  v"X.Y.Z",
  function upgrade_X_Y_Z(s::UpgradeState, dict::AbstractDict{Symbol, Any})
    # 1. Recurse into containers and nested objects first
    upgrade_recursive(upgrade_X_Y_Z, s, dict)

    # 2. Determine the type name of the current node
    if dict[:_type] isa AbstractDict && haskey(dict[:_type], :name)
      type_name = dict[:_type][:name]
    else
      type_name = dict[:_type]
    end

    # 3. Apply type-specific transformations
    if type_name == "MyType"
      # rename a field in the data
      dict[:data][:new_field] = pop!(dict[:data], :old_field)
    elseif type_name == "AnotherType"
      # change type parameter structure
      old_params = dict[:_type][:params]
      dict[:_type][:params] = Dict{Symbol, Any}(:renamed => old_params[:original])
    end

    return dict
  end
))
```

`upgrade_recursive` handles traversal into containers (`Vector`, `Matrix`,
`Tuple`, `NamedTuple`, `Dict`) and known compound types automatically, so the
body of the upgrade function only needs to handle the specific type changes
introduced in that version. The format it expects for containers depends on the
version of the running script, available as `s.version`; when an upgrade
script changes the format of a container, `upgrade_recursive` must branch on
that version rather than on the keys it finds.

###### Common patterns

**Renaming a type** — use the `rename_types` helper:
```julia
renamings = Dict{String,String}("OldName" => "NewName")
return rename_types(dict, renamings)
```

**Renaming a data field**:
```julia
if type_name == "MyType" && haskey(dict[:data], :old_name)
  dict[:data][:new_name] = pop!(dict[:data], :old_name)
end
```

**Flattening a nested type-params wrapper** — if a type previously stored
all its contextual data under a single params key and now stores them flat:
```julia
if type_name == "MyType" && haskey(dict[:_type][:params], :wrapper)
  wrapper = dict[:_type][:params][:wrapper]
  # promote each inner key to the top level
  for (k, v) in wrapper[:params]
    dict[:_type][:params][k] = v
  end
  delete!(dict[:_type][:params], :wrapper)
end
```

```@docs
Oscar.Serialization.UpgradeScript
```

Each node has the structure:
```
:_type => ...   # type info (name string or dict with :name/:params)
:data  => ...   # the serialized data
```

The typical structure of an upgrade function is:

```julia
push!(upgrade_scripts_set, UpgradeScript(
  v"X.Y.Z",
  function upgrade_X_Y_Z(s::UpgradeState, dict::AbstractDict{Symbol, Any})
    # 1. Recurse into containers and nested objects first
    upgrade_recursive(upgrade_X_Y_Z, s, dict)

    # 2. Determine the type name of the current node
    if dict[:_type] isa AbstractDict && haskey(dict[:_type], :name)
      type_name = dict[:_type][:name]
    else
      type_name = dict[:_type]
    end

    # 3. Apply type-specific transformations
    if type_name == "MyType"
      # change type parameter structure
      old_params = dict[:_type][:params]
      dict[:_type][:params] = Dict{Symbol, Any}(:renamed => old_params[:original])
    
      # change data structure
      dict[:data][:new_pos] = dict[:data][:old_pos]
    end

    return dict
  end
))
```

`upgrade_recursive` handles traversal into containers (`Vector`, `Set`, `Matrix`,
`MultiDimArray`, `Tuple`, `NamedTuple`, `Dict`) and known compound types automatically, so the
body of the upgrade function only needs to handle the specific type changes
introduced in that version.

###### Common patterns

**Renaming a type** — use the `rename_types` helper:
```julia
renamings = Dict{String,String}("OldName" => "NewName")
return rename_types(dict, renamings)
```

**Renaming a data field**:
```julia
if type_name == "MyType" && haskey(dict[:data], :old_name)
  dict[:data][:new_name] = pop!(dict[:data], :old_name)
end
```


## Challenges
This section documents the various challenges we (will) encounter while
implementing this feature.
- OSCAR is based on several subsystems, some of which already have their own
  serialization. We want this to be compatible, if possible in both directions.
- Many mathematical objects need context to be understood. A polynomial needs
  the ring it lives in, a group element needs the surrounding group, a divisor
  needs the underlying variety, etc. We will need a way to store this context
  along the objects.
- Context should not be stored twice: A matrix of polynomials should only store
  the surrounding ring once.
- Support other data formats: It has been proposed to not only support JSON,
  but binary formats needed for HPC communication as well. It is unclear
  whether this needs a separate implementation.
- Versioning and upgrading: Work on OSCAR will change what its objects look
  like. Nevertheless, we still want to be able load data written by older
  versions of OSCAR. For this we intend to develop an upgrade mechanism.

Another important point is the wider mathematical context of the data and code.
For data associated to a publication, this context is provided by the paper.

## Goals

The general goal is to make mathematical data
[FAIR](https://en.wikipedia.org/wiki/FAIR_data), a goal for which we cooperate
with the [MaRDI](https://www.mardi4nfdi.de/about/mission) project.

The ramifications of making mathematical data FAIR are manifold.
- It becomes easier to exchange data and code with fellow mathematicians,
  enhancing communication and boosting research.
- Computer experiments and new implementations require a lot of work and hence
  deserve to be recognized in form of a publication. Standardizing data plays
  an important role for this process.
- Future generations of mathematicians will be able to reuse both data and code
  if we establish a FAIR culture.

# External Implementations

Any external body implementing a save/load following the `.mrdi` format specification
and using the OSCAR namespace should be sure to check validity against our schema defined
[here](https://www.oscar-system.org/schemas/mrdi.json).

We make no attempt whatsoever to verify the mathematics of the file, and neither
should anyone implementing a save/load. Loading should not throw a parse error
if the mathematics of the file is incorrect, the file should be parsed and allow
the computer algebra system to throw the error. We cannot guarantee that any file
that has been manipulated by hand is still valid and should be validated against
the schema. In the same way we cannot guarantee that any files created externally
are valid in terms of the mathematics either, these will not lead to a parse error
but instead will be handle as though the incorrect input has been passed to one
of the OSCAR functions.

External implementations should not be expected to read or write all possible OSCAR types.
It is perfectly valid for external implementations to throw parse errors when a certain
file format is unexpected. For example, OSCAR will parse a `QQFieldElem` that has data value
"0 0 7 // - 1 0" as `-7//10`, even though this is not how it is serialized. We feel
we should not restrict users when deserializing to formats that may have issues deserializing
the same format externally.

Allowing extensions to JSON is not recommended, this is to keep the scope
of possible software that can parse the given JSON as large as possible.
For example some JSON extensions allow comments in the files, OSCAR cannot
parse such JSONs and we recommend that any comments should be placed in the
meta field.

When writing UUIDs, adhere to version four UUIDs specified by RFC 4122.
