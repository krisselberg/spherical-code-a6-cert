using LasserreSphericalCodes, ClusteredLowRankSolver, LinearAlgebra, IterTools, Random, SHA
const L = LasserreSphericalCodes
const CLRS = ClusteredLowRankSolver
const Nemo = CLRS.Nemo
const QQ = CLRS.QQ
const PINNED_N6_ZONAL_MANIFEST_SHA256 = "0ed18a4ab7fffdd1be9848a62d3642f8c0694941c26bafa2267f831c277f24ac"

function rss_gib()
    if Sys.islinux() && isfile("/proc/self/status")
        for line in eachline("/proc/self/status")
            if startswith(line, "VmRSS:")
                return round(parse(Int, split(line)[2]) / 1048576.0, digits=2)
            end
        end
    end
    return -1.0
end

function hwm_gib()
    if Sys.islinux() && isfile("/proc/self/status")
        for line in eachline("/proc/self/status")
            if startswith(line, "VmHWM:")
                return round(parse(Int, split(line)[2]) / 1048576.0, digits=2)
            end
        end
    end
    return -1.0
end

function fmt_rss()
    v = rss_gib()
    return v < 0 ? "N/A" : "$(v) GiB"
end

function fmt_hwm()
    v = hwm_gib()
    return v < 0 ? "N/A" : "$(v) GiB"
end

function is_exact_identity(T::CLRS.QQMatrix)
    r, c = CLRS.nrows(T), CLRS.ncols(T)
    r == c || return false
    for i in 1:r, j in 1:c
        T[i, j] == (i == j ? QQ(1) : QQ(0)) || return false
    end
    return true
end

function is_exact_symmetric(M::CLRS.QQMatrix)
    r, c = CLRS.nrows(M), CLRS.ncols(M)
    r == c || return false
    for i in 1:r, j in (i+1):c
        M[i, j] == M[j, i] || return false
    end
    return true
end

# Certified conservative rational lower bound on min_i d_i (natural LDL^T pivots d_i = L_{ii}^2)
# verified directly via Arb interval inequality (C[i,i]^2 > Arb(q)) for every diagonal entry.
function certify_min_ldl_pivot(A::CLRS.QQMatrix; prec::Int=256, maxprec::Int=2^14)
    p = prec
    while p <= maxprec
        F = Nemo.ArbField(p)
        B = F.(A)
        C = nothing
        try
            C = Nemo.cholesky(B)
        catch
            p *= 2
            continue
        end
        s = CLRS.nrows(A)
        min_flt = Inf
        diags = Vector{Any}(undef, s)
        for i in 1:s
            di = C[i, i] * C[i, i]
            diags[i] = di
            val_f = Float64(di)
            if val_f < min_flt
                min_flt = val_f
            end
        end
        if !(min_flt > 0.0 && isfinite(min_flt))
            p *= 2
            continue
        end
        exp10 = floor(Int, log10(min_flt))
        mant = floor(Int, min_flt / (10.0^exp10) * 100.0)
        cand_m = max(1, mant - 1)
        cand_e = -(exp10 - 2)
        for step in 0:12
            if cand_e >= 0
                q_rat = Rational{BigInt}(cand_m, big(10)^cand_e)
            else
                q_rat = Rational{BigInt}(cand_m * big(10)^(-cand_e), big(1))
            end
            q_arb = F(QQ(q_rat))
            if all(di > q_arb for di in diags)
                return true, q_rat, p
            end
            if cand_m > 1
                cand_m = max(1, div(cand_m, 2))
            else
                cand_e += 1
            end
        end
        p *= 2
    end
    return false, Rational{BigInt}(0, 1), maxprec
end

function write_pivots_json(out_path::String, foldername::String, n::Int, costheta::Rational{BigInt},
                           Npoints::Rational{BigInt}, pivot_records::Vector{Tuple{String, Int, Int, Rational{BigInt}}})
    sort!(pivot_records, by = r -> r[1])
    min_piv = minimum(r[4] for r in pivot_records)
    out_dir = dirname(abspath(out_path))
    !isempty(out_dir) && mkpath(out_dir)
    open(out_path, "w") do io
        println(io, "{")
        println(io, "  \"schema_version\": \"1.1.0\",")
        println(io, "  \"n\": $n,")
        println(io, "  \"costheta\": \"$(numerator(costheta))/$(denominator(costheta))\",")
        println(io, "  \"certified_bound\": \"$(numerator(Npoints))/$(denominator(Npoints))\",")
        println(io, "  \"block_count\": $(length(pivot_records)),")
        println(io, "  \"min_pivot_lo\": \"$(numerator(min_piv))/$(denominator(min_piv))\",")
        println(io, "  \"all_pivots_ge_1e_16\": $(min_piv >= Rational{BigInt}(1, big(10)^16)),")
        println(io, "  \"blocks\": [")
        for (idx, (bname, dim, prec_used, q)) in enumerate(pivot_records)
            comma = (idx < length(pivot_records)) ? "," : ""
            println(io, "    {\"block\": \"$bname\", \"dim\": $dim, \"arb_prec\": $prec_used, \"pivot_lo\": \"$(numerator(q))/$(denominator(q))\"}$comma")
        end
        println(io, "  ]")
        println(io, "}")
    end
end

@inline function pack_ev(ev::Vector{Int}, nvars_R::Int)
    (nvars_R <= 8) || error("nvars_R=$nvars_R exceeds 8-lane UInt64 exponent packer")
    k = UInt64(0)
    @inbounds for d in 1:nvars_R
        e = ev[d]
        (0 <= e < 128) || error("Exponent $e out of safe UInt64 lane bounds")
        k |= UInt64(e) << (8 * (d - 1))
    end
    return k
end

function verify_dense_file_complete(fpath::String)
    open(fpath, "r") do io
        eof(io) && error("Empty dense/transform file: $(basename(fpath))")
        hdr = split(readline(io))
        length(hdr) == 2 || error("Malformed matrix header in $(basename(fpath))")
        r = parse(Int, hdr[1])
        c = parse(Int, hdr[2])
        (r >= 1 && r == c) || error("Non-square or empty matrix ($r x $c) in $(basename(fpath))")
        row_count = 0
        for line in eachline(io)
            row_count += 1
            row_count <= r || error("Trailing data after row $r in $(basename(fpath))")
            length(split(line)) == c || error("Row $row_count column count mismatch in $(basename(fpath))")
        end
        row_count == r || error("Truncated matrix file $(basename(fpath)): got $row_count rows, expected $r")
    end
    return true
end

function verify_poly_file_complete(fpath::String)
    open(fpath, "r") do io
        eof(io) && error("Empty polynomial file: $(basename(fpath))")
        hdr = split(readline(io))
        length(hdr) == 2 || error("Malformed polynomial header in $(basename(fpath))")
        npref = parse(Int, hdr[1])
        vlen = parse(Int, hdr[2])
        (npref >= 1 && vlen >= 1) || error("Invalid polynomial header ($npref, $vlen) in $(basename(fpath))")
        expected_blocks = npref * (1 + vlen)
        blocks = 0
        in_block = false
        for line in eachline(io)
            if isempty(strip(line))
                blocks += 1
                in_block = false
                blocks <= expected_blocks || error("Trailing data after $expected_blocks polynomial blocks in $(basename(fpath))")
            else
                in_block = true
            end
        end
        if in_block
            blocks += 1
        end
        blocks == expected_blocks || error("Polynomial block count mismatch in $(basename(fpath)): got $blocks, expected $expected_blocks")
    end
    return true
end

function canonical_sos_keys()
    return [
        Set{Any}([Any[:sos1]]),
        Set{Any}([Any[:sos2, i] for i in 1:2]),
        Set{Any}([Any[:sos3, i, j] for i in 1:5 for j in 1:3]),
        Set{Any}([Any[:sos4, i, j] for i in 1:12 for j in 1:5]),
    ]
end

function validate_block_inventory(matrices::Dict, transformations::Dict, sos_matrices::Vector, irreps::Vector;
                                  file_count::Int=-1, generic_mode::Bool=false)
    mkeys = Set{Any}(keys(matrices))
    tkeys = Set{Any}(keys(transformations))
    if mkeys != tkeys
        error("Inventory mismatch: dense block keys != transform block keys (missing_t=$(setdiff(mkeys, tkeys)), extra_t=$(setdiff(tkeys, mkeys)))")
    end
    irrep_set = Set{Any}(irreps)
    missing_irreps = setdiff(irrep_set, mkeys)
    if !isempty(missing_irreps)
        error("Inventory mismatch: missing $(length(missing_irreps)) irrep dense blocks: $(collect(missing_irreps)[1:min(5, end)])")
    end
    sos_seen = Set{Any}()
    canon_sos = canonical_sos_keys()
    for k in 1:4
        if isempty(sos_matrices[k])
            error("Inventory mismatch: constraint $k has 0 SOS polynomial files")
        end
        k_keys = Set{Any}(keys(sos_matrices[k]))
        if !generic_mode && k_keys != canon_sos[k]
            missing_k = setdiff(canon_sos[k], k_keys)
            extra_k = setdiff(k_keys, canon_sos[k])
            error("Canonical SOS inventory mismatch on constraint $k: expected $(length(canon_sos[k])) canonical blocks, got $(length(k_keys)) (missing=$(length(missing_k)), extra=$(length(extra_k)))")
        end
        for bkey in k_keys
            if bkey in irrep_set
                error("Inventory mismatch: SOS block $bkey collides with irrep block")
            end
            if bkey in sos_seen
                error("Inventory mismatch: duplicate SOS block $bkey across constraints")
            end
            if !(bkey in mkeys)
                error("Inventory mismatch: SOS polynomial block $bkey (constraint $k) has no matching dense matrix")
            end
            push!(sos_seen, bkey)
        end
    end
    expected_keys = union(irrep_set, sos_seen)
    extra_dense = setdiff(mkeys, expected_keys)
    if !isempty(extra_dense)
        error("Inventory mismatch: $(length(extra_dense)) unreferenced orphan dense blocks: $(collect(extra_dense)[1:min(5, end)])")
    end
    if !haskey(matrices, [0, 0])
        error("Inventory mismatch: missing trivial-representation objective block [0, 0]")
    end
    if !generic_mode
        expected_sos_total = sum(length, canon_sos)
        expected_dense_total = length(irreps) + expected_sos_total
        expected_file_count = 2 * expected_dense_total + expected_sos_total + 1
        length(matrices) == expected_dense_total || error("Canonical dense block count mismatch: got $(length(matrices)), expected $expected_dense_total")
        if file_count >= 0 && file_count != expected_file_count
            error("Canonical file count mismatch: got $file_count files, expected $expected_file_count")
        end
    end
    return true
end

function expected_zonal_filenames(n::Int, t::Int, irreps::Vector, weven::Vector)
    expected = Set{String}()
    for idx in eachindex(irreps)
        lam = irreps[idx]
        w = weven[idx]
        for i in eachindex(w), j in 1:i
            push!(expected, "pol-$(n)-$(t)-$(lam)-$(w[i])-$(w[j]).txt")
        end
    end
    return expected
end

function parse_zonal_manifest(manifest_path::String, expected_files::Set{String};
                              require_pinned_digest::Bool=false)
    isfile(manifest_path) || error("Missing zonal SHA-256 manifest: $manifest_path")
    if require_pinned_digest
        manifest_sha = bytes2hex(SHA.sha256(read(manifest_path)))
        manifest_sha == PINNED_N6_ZONAL_MANIFEST_SHA256 ||
            error("Zonal manifest SHA-256 mismatch: got $manifest_sha, expected pinned $PINNED_N6_ZONAL_MANIFEST_SHA256")
    end
    manifest = Dict{String, String}()
    for raw_line in eachline(manifest_path)
        s = strip(raw_line)
        isempty(s) && continue
        m = match(r"^([0-9a-fA-F]{64})\s+(.+)$", s)
        m !== nothing || error("Malformed line in zonal SHA-256 manifest: $s")
        digest = lowercase(String(m.captures[1]))
        raw_fn = String(m.captures[2])
        fn = startswith(raw_fn, "./") ? raw_fn[3:end] : raw_fn
        (!occursin("/", fn) && !occursin("\\", fn) && !occursin("..", fn)) || error("Invalid filename in zonal manifest: $raw_fn")
        haskey(manifest, fn) && error("Duplicate filename in zonal manifest: $fn")
        manifest[fn] = digest
    end
    manifest_keys = Set{String}(keys(manifest))
    if manifest_keys != expected_files
        missing_k = setdiff(expected_files, manifest_keys)
        extra_k = setdiff(manifest_keys, expected_files)
        error("Zonal manifest key mismatch: expected $(length(expected_files)) files, got $(length(manifest_keys)) (missing=$(length(missing_k)), extra=$(length(extra_k)))")
    end
    return manifest
end

function check_no_zonal_symlinks(n::Int)
    for p in ("cache", joinpath("cache", "zonalstore"), joinpath("cache", "zonalstore", string(n)))
        islink(p) && error("Refusing symlinked zonal cache path: $p")
    end
    return true
end

function find_preexisting_zonal_integrands(cache_root::String="cache")
    found = String[]
    zroot = joinpath(cache_root, "zonalstore")
    if isdir(zroot)
        for (root, _, files) in walkdir(zroot)
            for fn in files
                if startswith(fn, "pol-2-") && endswith(fn, ".txt")
                    push!(found, joinpath(root, fn))
                end
            end
        end
    end
    return found
end

function check_cold_zonal_clean(cache_root::String="cache")
    if ispath(cache_root) || islink(cache_root)
        error("Refusing pre-existing cache path '$cache_root' under --require-cold-zonal (cold mode requires no pre-existing cache/ directory or pol-2-*.txt integrands)")
    end
    integrands = find_preexisting_zonal_integrands(cache_root)
    if !isempty(integrands)
        error("Refusing pre-existing pol-2-*.txt zonal integrands under --require-cold-zonal ($(length(integrands)) files present)")
    end
    return true
end

function verify_zonal_dir_exact(n::Int, expected_files::Set{String}, manifest::Union{Nothing, Dict{String, String}})
    check_no_zonal_symlinks(n)
    zdir = joinpath("cache", "zonalstore", string(n))
    isdir(zdir) || error("Missing zonal store directory: $zdir")
    present = Set{String}(readdir(zdir))
    if present != expected_files
        missing_f = setdiff(expected_files, present)
        extra_f = setdiff(present, expected_files)
        error("Zonal cache inventory mismatch in $zdir: expected $(length(expected_files)) files, found $(length(present)) (missing=$(length(missing_f)), extra=$(length(extra_f)))")
    end
    for fn in sort(collect(expected_files))
        fpath = joinpath(zdir, fn)
        (!islink(fpath) && isfile(fpath)) || error("Invalid or symlinked zonal file: $fpath")
        if manifest !== nothing
            actual = bytes2hex(SHA.sha256(read(fpath)))
            exp_sha = manifest[fn]
            actual == exp_sha || error("Zonal SHA-256 mismatch on $fn: got $actual, expected $exp_sha")
        end
    end
    return true
end

# Bit-exact evaluation of v^T * M * v over QQ[x_1..x_m]
# Splits M == M_small + M_big exactly so sparse large Dixon entries never contaminate dense small rows.
function exact_quadform_split(M::Matrix{Rational{BigInt}}, v::Vector{Nemo.QQMPolyRingElem})
    s = length(v)
    (size(M) == (s, s)) || error("Verification invariant failed: size(M) == (s, s)")
    R = parent(v[1])
    nvars_R = Nemo.nvars(R)
    big_entries = Tuple{Int, Int, Nemo.QQFieldElem}[]
    has_small = false
    V_small = CLRS.zero_matrix(QQ, s, s)
    for j in 1:s, i in 1:s
        val = M[i, j]
        iszero(val) && continue
        if Base.ndigits(denominator(val), base=2) > 200 || Base.ndigits(abs(numerator(val)), base=2) > 200
            push!(big_entries, (i, j, QQ(val)))
        else
            V_small[i, j] = QQ(val)
            has_small = true
        end
    end
    res_poly = zero(R)
    if has_small
        mp_idx = Dict{Vector{Int}, Int}()
        mp_evs = Vector{Vector{Int}}()
        for a in 1:s
            for ev in Nemo.exponent_vectors(v[a])
                if !haskey(mp_idx, ev)
                    push!(mp_evs, ev)
                    mp_idx[ev] = length(mp_evs)
                end
            end
        end
        np = length(mp_evs)
        if np > 0
            Pt = CLRS.zero_matrix(QQ, np, s)
            for a in 1:s
                for (c, ev) in zip(Nemo.coefficients(v[a]), Nemo.exponent_vectors(v[a]))
                    Pt[mp_idx[ev], a] = c
                end
            end
            C = (Pt * V_small) * transpose(Pt)
            pkeys = UInt64[pack_ev(ev, nvars_R) for ev in mp_evs]
            acc = Dict{UInt64, Nemo.QQFieldElem}()
            sizehint!(acc, 16384)
            for i in 1:np
                pk = pkeys[i]
                cii = C[i, i]
                if !iszero(cii)
                    k2 = pk + pk
                    if haskey(acc, k2); Nemo.add!(acc[k2], acc[k2], cii); else; acc[k2] = deepcopy(cii); end
                end
                for j in (i+1):np
                    cij = C[i, j]; cji = C[j, i]
                    if !iszero(cij) || !iszero(cji)
                        k2 = pk + pkeys[j]
                        if haskey(acc, k2)
                            iszero(cij) || Nemo.add!(acc[k2], acc[k2], cij)
                            iszero(cji) || Nemo.add!(acc[k2], acc[k2], cji)
                        else
                            acc[k2] = cij + cji
                        end
                    end
                end
            end
            ctx = Nemo.MPolyBuildCtx(R)
            evbuf = zeros(Int, nvars_R)
            for (k2, c) in acc
                iszero(c) && continue
                @inbounds for d in 1:nvars_R
                    evbuf[d] = Int((k2 >> (8 * (d - 1))) & UInt64(0xff))
                end
                Nemo.push_term!(ctx, c, copy(evbuf))
            end
            res_poly += Nemo.finish(ctx)
        end
    end
    if !isempty(big_entries)
        pair_val = Dict{Tuple{Int,Int}, Nemo.QQFieldElem}()
        for (i, j, val) in big_entries
            key = i <= j ? (i, j) : (j, i)
            if haskey(pair_val, key)
                pair_val[key] = pair_val[key] + val
            else
                pair_val[key] = val
            end
        end
        acc_big = Dict{UInt64, Nemo.QQFieldElem}()
        tmp = QQ(0)
        for ((a, b), coeff_ab) in pair_val
            iszero(coeff_ab) && continue
            p_ab = v[a] * v[b]
            for (c, ev) in zip(Nemo.coefficients(p_ab), Nemo.exponent_vectors(p_ab))
                k2 = pack_ev(ev, nvars_R)
                Nemo.mul!(tmp, c, coeff_ab)
                if haskey(acc_big, k2)
                    Nemo.add!(acc_big[k2], acc_big[k2], tmp)
                else
                    acc_big[k2] = deepcopy(tmp)
                end
            end
        end
        ctx = Nemo.MPolyBuildCtx(R)
        evbuf = zeros(Int, nvars_R)
        for (k2, c) in acc_big
            iszero(c) && continue
            @inbounds for d in 1:nvars_R
                evbuf[d] = Int((k2 >> (8 * (d - 1))) & UInt64(0xff))
            end
            Nemo.push_term!(ctx, c, copy(evbuf))
        end
        res_poly += Nemo.finish(ctx)
    end
    return res_poly
end

function parse_and_validate_metadata(lines::Vector{String};
                                     expect_n::Union{Nothing, Int}=nothing,
                                     expect_costheta::Union{Nothing, Rational{BigInt}}=nothing,
                                     expect_objective::Union{Nothing, Rational{BigInt}}=nothing,
                                     expect_degrees::Union{Nothing, Tuple{Int, Int, Int}}=nothing)
    (length(lines) == 2) || error("Invalid metadata.txt line count: expected exactly 2 logical lines, got $(length(lines))")
    (lines[1] == "codebound") || error("Invalid metadata.txt header: expected exact 'codebound'")
    data = split(lines[2])
    (length(data) == 6) || error("Malformed metadata.txt: expected 6 fields (n Npoints costheta d1 d2 d3), got $(length(data))")
    n, d1, d2, d3 = parse.(Int, data[[1, 4, 5, 6]])
    Npoints, costheta = parse.(Rational{BigInt}, data[2:3])
    (n >= 3) || error("Verification invariant failed: dimension n=$n must be >= 3")
    (-1 < costheta < 1) || error("Verification invariant failed: angle cosine costheta=$costheta must satisfy -1 < costheta < 1")
    (Npoints > 0) || error("Verification invariant failed: objective Npoints=$Npoints must be > 0")
    (d1 >= 0 && d2 >= d1 && d3 >= d1) || error("Verification invariant failed: require 0 <= d1 <= d2 and d1 <= d3, got (d1=$d1, d2=$d2, d3=$d3)")
    if expect_n !== nothing
        (n == expect_n) || error("Dimension mismatch: metadata n=$n != expected $expect_n")
    end
    if expect_costheta !== nothing
        (costheta == expect_costheta) || error("Angle mismatch: metadata costheta=$costheta != expected $expect_costheta")
    end
    if expect_objective !== nothing
        (Npoints == expect_objective) || error("Objective mismatch: metadata Npoints=$Npoints != expected $expect_objective")
    end
    if expect_degrees !== nothing
        ((d1, d2, d3) == expect_degrees) || error("Degree mismatch: metadata (d1,d2,d3)=($d1,$d2,$d3) != expected $expect_degrees")
    end
    return n, Npoints, costheta, d1, d2, d3
end

function parse_cli_args(args::Vector{String})
    length(args) >= 1 || error("Usage: julia verify_streaming.jl <proof_dir|--selftest-only> --zonal-sha256=<manifest> --expect-n=<int> --expect-costheta=<p//q> --expect-objective=<p//q> --expect-degrees=<d1,d2,d3> [--require-cold-zonal] [--emit-pivots=<out.json>] [--generic-mode]")
    if args[1] == "--selftest-only"
        length(args) == 1 || error("Unexpected extra arguments with --selftest-only")
        return (selftest_only=true, folder="", emit_pivots=nothing, expect_n=nothing,
                expect_costheta=nothing, expect_objective=nothing, expect_degrees=nothing,
                zonal_sha256=nothing, require_cold_zonal=false, generic_mode=false)
    end
    startswith(args[1], "--") && error("First argument must be <proof_dir> or --selftest-only, got $(args[1])")
    folder = args[1]
    emit_pivots = nothing
    expect_n = nothing
    expect_costheta = nothing
    expect_objective = nothing
    expect_degrees = nothing
    zonal_sha256 = nothing
    require_cold_zonal = false
    generic_mode = false
    seen_flags = Set{String}()

    for arg in args[2:end]
        flag_name = occursin("=", arg) ? String(split(arg, "=", limit=2)[1]) : arg
        if flag_name in seen_flags
            error("Duplicate CLI flag rejected: $flag_name")
        end
        push!(seen_flags, flag_name)

        if startswith(arg, "--emit-pivots=")
            val = String(split(arg, "=", limit=2)[2])
            !isempty(val) || error("--emit-pivots requires a non-empty path")
            emit_pivots = val
        elseif startswith(arg, "--expect-n=")
            expect_n = parse(Int, split(arg, "=", limit=2)[2])
        elseif startswith(arg, "--expect-costheta=")
            expect_costheta = parse(Rational{BigInt}, split(arg, "=", limit=2)[2])
        elseif startswith(arg, "--expect-objective=")
            expect_objective = parse(Rational{BigInt}, split(arg, "=", limit=2)[2])
        elseif startswith(arg, "--expect-degrees=")
            ds = parse.(Int, split(split(arg, "=", limit=2)[2], ","))
            length(ds) == 3 || error("--expect-degrees requires 3 comma-separated integers d1,d2,d3")
            expect_degrees = (ds[1], ds[2], ds[3])
        elseif startswith(arg, "--zonal-sha256=")
            val = String(split(arg, "=", limit=2)[2])
            !isempty(val) || error("--zonal-sha256 requires a non-empty manifest path")
            zonal_sha256 = val
        elseif arg == "--require-cold-zonal"
            require_cold_zonal = true
        elseif arg == "--generic-mode"
            generic_mode = true
        else
            error("Unknown argument: $arg")
        end
    end

    if !generic_mode
        (expect_n !== nothing && expect_costheta !== nothing &&
         expect_objective !== nothing && expect_degrees !== nothing &&
         zonal_sha256 !== nothing) ||
            error("Release mode requires --zonal-sha256 plus all four target flags: --expect-n, --expect-costheta, --expect-objective, --expect-degrees (pass --generic-mode for unbound exploratory runs)")
    end

    return (selftest_only=false, folder=folder, emit_pivots=emit_pivots, expect_n=expect_n,
            expect_costheta=expect_costheta, expect_objective=expect_objective, expect_degrees=expect_degrees,
            zonal_sha256=zonal_sha256, require_cold_zonal=require_cold_zonal, generic_mode=generic_mode)
end

function selftest()
    Random.seed!(20261213)
    R, x = Nemo.polynomial_ring(QQ, 6)
    v = [x[1]^2 + 3*x[2] - 1//2, x[3]*x[4] + 5//7*x[5]^2, x[6]^3 - 2*x[1]*x[6], x[2]*x[5] + 1//3]
    s = length(v)
    M = [Rational{BigInt}(rand(-50:50), big(10)^20) for _ in 1:s, _ in 1:s]
    M = (M + transpose(M)) .// 2
    M[2, 3] = Rational{BigInt}(big(10)^2000 + 7, big(10)^2000 + 13)
    M[3, 2] = M[2, 3]
    M[1, 4] = Rational{BigInt}(-big(7)^900, big(11)^850)
    M[4, 1] = M[1, 4]
    r_stock = LinearAlgebra.dot(v, M * v)
    r_fast = exact_quadform_split(M, v)
    (r_stock == r_fast) || error("SELFTEST MISMATCH!")
    M_asym = CLRS.zero_matrix(QQ, 2, 2)
    M_asym[1, 1] = QQ(1); M_asym[2, 2] = QQ(1); M_asym[1, 2] = QQ(-1000); M_asym[2, 1] = QQ(0)
    (!is_exact_symmetric(M_asym)) || error("SELFTEST ASYMMETRY REJECTION BROKEN!")
    inv_rejected = false
    try
        validate_block_inventory(Dict([0, 0] => 1), Dict([0, 0] => 1), [Dict(:s1 => 1), Dict(:s2 => 1), Dict(:s3 => 1), Dict(:s4 => 1)], [[0, 0], [1, 0]])
    catch
        inv_rejected = true
    end
    (inv_rejected) || error("SELFTEST INVENTORY REJECTION BROKEN!")
    canon = canonical_sos_keys()
    m_extra = Dict{Any, Any}([0, 0] => 1)
    t_extra = Dict{Any, Any}([0, 0] => 1)
    sos_extra = [Dict{Any, Any}() for _ in 1:4]
    for k in 1:4, key in canon[k]
        m_extra[key] = 1; t_extra[key] = 1; sos_extra[k][key] = 1
    end
    extra_key = Any[:sos1, 99]
    m_extra[extra_key] = 1; t_extra[extra_key] = 1; sos_extra[1][extra_key] = 1
    extra_rejected = false
    try
        validate_block_inventory(m_extra, t_extra, sos_extra, [[0, 0]]; file_count=2*80+79+1, generic_mode=false)
    catch
        extra_rejected = true
    end
    extra_rejected || error("SELFTEST EXTRA-SOS INVENTORY REJECTION BROKEN!")
    n_t, N_t, ct_t, d1_t, d2_t, d3_t = parse_and_validate_metadata(["codebound", "6 3399//100 1//3 14 20 20"];
        expect_n=6, expect_costheta=Rational{BigInt}(1, 3), expect_objective=Rational{BigInt}(3399, 100), expect_degrees=(14, 20, 20))
    (n_t == 6 && N_t == Rational{BigInt}(3399, 100) && ct_t == Rational{BigInt}(1, 3) && (d1_t, d2_t, d3_t) == (14, 20, 20)) || error("SELFTEST METADATA PARSE BROKEN!")
    for bad_lines in (
        ["wrongheader", "6 3399//100 1//3 14 20 20"],
        ["codebound", "6 3399//100 1//3 14 20 20", ""],
        ["codebound", "6 3399//100 1//3 14 20 20", "-1 1//3"],
        ["codebound", "6 3399//100 1//3 14 20"],
        ["codebound", "6 3399//100 1//3 14 20 20 0"],
        ["codebound", "2 3399//100 1//3 14 20 20"],
        ["codebound", "6 3399//100 1//1 14 20 20"],
        ["codebound", "6 0//1 1//3 14 20 20"],
        ["codebound", "6 3399//100 1//3 14 12 20"],
        ["codebound", "6 3399//100 1//3 14 20 10"],
    )
        rejected = false
        try
            parse_and_validate_metadata(bad_lines)
        catch
            rejected = true
        end
        rejected || error("SELFTEST METADATA REJECTION BROKEN on $bad_lines!")
    end
    for bad_cli in (
        String["proofdir", "--expect-n=7", "--expect-n=6", "--expect-costheta=1//3", "--expect-objective=3399//100", "--expect-degrees=14,20,20", "--zonal-sha256=a.txt"],
        String["proofdir", "--expect-n=6"],
        String["proofdir", "--expect-n=6", "--expect-costheta=1//3", "--expect-objective=3399//100", "--expect-degrees=14,20,20"],
        String["proofdir", "--zonal-sha256=a.txt", "--zonal-sha256=b.txt", "--expect-n=6", "--expect-costheta=1//3", "--expect-objective=3399//100", "--expect-degrees=14,20,20"],
    )
        rejected = false
        try
            parse_cli_args(bad_cli)
        catch
            rejected = true
        end
        rejected || error("SELFTEST CLI REJECTION BROKEN on $bad_cli!")
    end
    mktempdir() do td
        cold_rejected = false
        try
            check_cold_zonal_clean(td)
        catch
            cold_rejected = true
        end
        cold_rejected || error("SELFTEST COLD-CACHE REJECTION BROKEN!")
        forged_path = joinpath(td, "forged_manifest.txt")
        write(forged_path, repeat("0", 64) * "  pol-6-2-[0, 0]-0-0.txt\n")
        forged_rejected = false
        try
            parse_zonal_manifest(forged_path, Set{String}(["pol-6-2-[0, 0]-0-0.txt"]); require_pinned_digest=true)
        catch
            forged_rejected = true
        end
        forged_rejected || error("SELFTEST PINNED-MANIFEST REJECTION BROKEN!")
    end
    println("SELFTEST exact_quadform_split BIT-EXACT + SYMMETRY + CANONICAL-INVENTORY + METADATA + CLI + PINNED-MANIFEST + COLD-CACHE PASSED!"); flush(stdout)
end

function verify_streaming(foldername::String;
                          emit_pivots::Union{Nothing, String}=nothing,
                          expect_n::Union{Nothing, Int}=nothing,
                          expect_costheta::Union{Nothing, Rational{BigInt}}=nothing,
                          expect_objective::Union{Nothing, Rational{BigInt}}=nothing,
                          expect_degrees::Union{Nothing, Tuple{Int, Int, Int}}=nothing,
                          zonal_sha256::Union{Nothing, String}=nothing,
                          require_cold_zonal::Bool=false,
                          generic_mode::Bool=false)
    t = 2
    t_total = time()
    meta_path = joinpath(foldername, "metadata.txt")
    isfile(meta_path) || error("Missing metadata.txt in $foldername")
    lines = readlines(meta_path)
    n, Npoints, costheta, d1, d2, d3 = parse_and_validate_metadata(
        lines;
        expect_n=expect_n,
        expect_costheta=expect_costheta,
        expect_objective=expect_objective,
        expect_degrees=expect_degrees,
    )
    println("Metadata: n=$n Npoints=$Npoints costheta=$costheta d1=$d1 d2=$d2 d3=$d3 [RSS=$(fmt_rss())]"); flush(stdout)

    matrices = Dict{Any, Any}()
    transformations = Dict{Any, Any}()
    rings = [Nemo.polynomial_ring(QQ, max(1, binomial(i, 2)))[1] for i=1:4]
    sos_matrices = [Dict{Any, Any}() for i=1:4]
    file_count = 0
    t_load = @elapsed begin
        for fname in sort(readdir(foldername))
            fpath = joinpath(foldername, fname)
            isfile(fpath) || error("Unexpected non-file entry in certificate directory: $fname")
            file_count += 1
            if fname == "metadata.txt"
                continue
            elseif startswith(fname, "dense_") && endswith(fname, ".txt")
                blockname = [occursin("sos", x) ? Symbol(x) : parse(Int, x) for x in split(fname[1:end-4], "_")[2:end]]
                haskey(matrices, blockname) && error("Duplicate dense block key $blockname from $fname")
                verify_dense_file_complete(fpath)
                matrices[blockname] = L.load_dense_matrix(fpath)
            elseif startswith(fname, "transform_") && endswith(fname, ".txt")
                blockname = [occursin("sos", x) ? Symbol(x) : parse(Int, x) for x in split(fname[1:end-4], "_")[2:end]]
                haskey(transformations, blockname) && error("Duplicate transform block key $blockname from $fname")
                verify_dense_file_complete(fpath)
                transformations[blockname] = L.load_dense_matrix(fpath)
            elseif startswith(fname, "poly_") && endswith(fname, ".txt")
                d = split(fname[1:end-4], "_")
                constraint = parse(Int, d[2])
                (1 <= constraint <= 4) || error("Invalid constraint index $constraint in $fname")
                blockname = [occursin("sos", x) ? Symbol(x) : parse(Int, x) for x in d[3:end]]
                haskey(sos_matrices[constraint], blockname) && error("Duplicate SOS poly key $blockname in constraint $constraint from $fname")
                verify_poly_file_complete(fpath)
                sos_matrices[constraint][blockname] = L.load_low_rank_matrix(fpath, rings[constraint])
            else
                error("Unrecognized file in certificate directory: $fname")
            end
        end
    end
    irreps = [lambda for lambda in L.lambdas(2, d1) if lambda[1] != lambda[2] || iseven(lambda[1])]
    validate_block_inventory(matrices, transformations, sos_matrices, irreps;
                             file_count=file_count, generic_mode=generic_mode)
    for k in keys(matrices)
        mr, mc = CLRS.nrows(matrices[k]), CLRS.ncols(matrices[k])
        tr, tc = CLRS.nrows(transformations[k]), CLRS.ncols(transformations[k])
        (mr == mc && tr == tc && mr == tr) || error("Dimension mismatch for block $k: dense=($mr,$mc) transform=($tr,$tc)")
    end

    raw_obj = matrices[[0, 0]][1, 1]
    if !generic_mode
        (raw_obj == QQ(Npoints)) || error("Raw trivial objective mismatch: dense_[0,0][1,1]=$raw_obj != metadata Npoints=$Npoints")
        for k in keys(transformations)
            is_exact_identity(transformations[k]) || error("Release mode requires exact identity transforms; non-identity transform found on block $k")
        end
    end
    println("Loaded $(length(matrices)) dense blocks + $(sum(length, sos_matrices)) SOS polys ($file_count files, canonical inventory exact) in $(round(t_load, digits=1))s [RSS=$(fmt_rss())]"); flush(stdout)

    representatives = [L.gram_matrix(m, QQ) for m=0:4]
    orbits = representatives[1:t+1]
    weven = [[k for k=0:lambda[1]-lambda[2] if iseven(L.countels(lambda, 2, k))] for lambda in irreps]
    d_tensor = [div(d2 - sum(lambda), 2) for lambda in irreps]
    admissible_tuples_list = [[(size(orbits[i], 2), j, k) for i in eachindex(orbits) for (j, k) in L.admissible_tuples(irreps[lambdaindex], size(orbits[i], 2), weven[lambdaindex], d_tensor[lambdaindex])] for lambdaindex in eachindex(irreps)]
    tuple_to_index = [Dict(admissible_tuples_list[lambdaindex][i] => i for i in eachindex(admissible_tuples_list[lambdaindex])) for lambdaindex in eachindex(irreps)]
    for lambdaindex in eachindex(irreps)
        lam = irreps[lambdaindex]
        expected_dim = length(admissible_tuples_list[lambdaindex])
        actual_dim = CLRS.nrows(matrices[lam])
        actual_dim == expected_dim || error("Irrep $lam dimension mismatch: got $actual_dim, expected $expected_dim")
    end

    expected_zonals = expected_zonal_filenames(n, t, irreps, weven)
    if !generic_mode && zonal_sha256 === nothing
        error("Release mode requires --zonal-sha256=<manifest> pinned to $PINNED_N6_ZONAL_MANIFEST_SHA256 (pass --generic-mode for unbound exploratory runs)")
    end
    zonal_manifest = (zonal_sha256 !== nothing) ? parse_zonal_manifest(zonal_sha256, expected_zonals; require_pinned_digest=!generic_mode) : nothing
    check_no_zonal_symlinks(n)
    if require_cold_zonal
        check_cold_zonal_clean("cache")
    end
    zdir = joinpath("cache", "zonalstore", string(n))
    existing_zonals = isdir(zdir) ? readdir(zdir) : String[]
    if isempty(existing_zonals)
        pre_integrands = find_preexisting_zonal_integrands("cache")
        if !isempty(pre_integrands)
            error("Refusing pre-existing pol-2-*.txt integrand files under cache/zonalstore/ before cold compute_PS ($(length(pre_integrands)) files present)")
        end
    end
    if zonal_manifest === nothing && !isempty(existing_zonals)
        error("Refusing unauthenticated pre-existing zonal cache in $zdir ($(length(existing_zonals)) files present); pass --zonal-sha256=<manifest> or run in an empty working directory")
    end
    if zonal_manifest !== nothing && !isempty(existing_zonals)
        verify_zonal_dir_exact(n, expected_zonals, zonal_manifest)
        println("Authenticated $(length(expected_zonals))/$(length(expected_zonals)) pre-generated zonal polynomial files against SHA-256 manifest [RSS=$(fmt_rss())]"); flush(stdout)
    end

    # 1. Exact symmetry (M == M^T over QQ) + Arb-ball Cholesky PSD check (unmodified L.checkpd_cholesky!)
    print("Checking exact symmetry (M == M^T) and strict positive definiteness (Arb-ball Cholesky) on all $(length(matrices)) matrices...")
    flush(stdout)
    pivot_records = Tuple{String, Int, Int, Rational{BigInt}}[]
    tm = @elapsed for (k, m) in matrices
        if !is_exact_symmetric(m)
            println(" FAILED! The matrix $k was NOT symmetric"); flush(stdout)
            return false
        end
        if !L.checkpd_cholesky(m)
            println(" FAILED! The matrix $k was not positive definite"); flush(stdout)
            return false
        end
        if emit_pivots !== nothing
            ok_p, q_lo, prec_used = certify_min_ldl_pivot(m)
            if !ok_p
                println(" FAILED! Could not certify positive LDL^T pivot bound for $k"); flush(stdout)
                return false
            end
            push!(pivot_records, (string(k), CLRS.nrows(m), prec_used, q_lo))
        end
    end
    println(" ALL $(length(matrices)) PASSED ($(round(tm, digits=1))s) [RSS=$(fmt_rss())]"); flush(stdout)
    if emit_pivots !== nothing
        write_pivots_json(emit_pivots, foldername, n, costheta, Npoints, pivot_records)
        min_p = minimum(r[4] for r in pivot_records)
        println("Wrote certified $(length(pivot_records))-block natural LDL^T pivot lower bounds to $emit_pivots (min_pivot_lo=$(numerator(min_p))/$(denominator(min_p)))"); flush(stdout)
    end

    # 2. Exact transformation T * M * T^T
    print("Transforming matrices to original problem...")
    flush(stdout)
    n_ident = 0
    tm = @elapsed for k in keys(matrices)
        if is_exact_identity(transformations[k])
            n_ident += 1
            matrices[k] = Matrix{Rational{BigInt}}(matrices[k])
        else
            !generic_mode && error("Non-identity transform rejected in release mode on block $k")
            matrices[k] = Matrix{Rational{BigInt}}(transformations[k] * matrices[k] * transpose(transformations[k]))
        end
    end
    transformations = nothing; GC.gc()
    println(" done ($n_ident/$(length(matrices)) exact identity, $(round(tm, digits=1))s) [RSS=$(fmt_rss())]"); flush(stdout)

    # 3. Zonal matrices (cold generation ONLY when cache is empty; skip compute_PS when already authenticated)
    if isempty(existing_zonals)
        for lambdaindex in eachindex(irreps)
            generated = L.compute_PS(n, irreps[lambdaindex], t, ws=weven[lambdaindex])
            if generated
                GC.gc()
            end
        end
        empty!(L.memoize_cache(L.integrateorthogonal))
        empty!(L.memoize_cache(L.integrateorthogonalmemoize))
        GC.gc()
    else
        println("Using $(length(expected_zonals))/$(length(expected_zonals)) SHA-256-authenticated zonal files (skipping compute_PS) [RSS=$(fmt_rss())]"); flush(stdout)
    end
    verify_zonal_dir_exact(n, expected_zonals, zonal_manifest)
    triv_val = L.evaluate_zonal_matrix(n, [0, 0], 0, 0, [rings[1](1) for _ in 1:6], FF=QQ)
    (triv_val == rings[1](1)) || error("Trivial zonal kernel check failed: expected 1, got $triv_val")
    if zonal_manifest !== nothing
        println("Verified $(length(expected_zonals))/$(length(expected_zonals)) zonal files + trivial kernel == 1 before constraint evaluation [RSS=$(fmt_rss())]"); flush(stdout)
    end

    # 4. Exact polynomial constraints k = 1..4 (verbatim sos_weights + prefactor + weighted degree ceiling checks)
    for k = 1:4
        print("Checking exact polynomial constraint $k/4...")
        flush(stdout)
        tm = @elapsed begin
            tr::Matrix{Any} = representatives[k + 1]
            R = rings[k]
            x = Nemo.gens(R)
            constraint = R(0)

            sos_weights = []
            if k == 2
                push!(sos_weights, (x[1] + 1) * (costheta - x[1]))
            elseif k >= 3
                push!(sos_weights, R(L.simple_det(tr)))
                weight_orbits = [[(y + 1) * (costheta - y) for y in x]]
                if k == 4
                    push!(weight_orbits, [R(L.simple_det(tr[S, S])) for S in IterTools.subsets(1:k, 3)])
                end
                for orbit in weight_orbits
                    for kk = 1:length(orbit)
                        g = sum(prod(orbit[S]) for S in IterTools.subsets(1:length(orbit), kk))
                        push!(sos_weights, g)
                    end
                end
            end

            for (i, (prefactors, vecs)) in sos_matrices[k]
                haskey(matrices, i) || error("Missing dense matrix for SOS block $i in constraint $k")
                length(prefactors) == length(vecs) && !isempty(prefactors) || error("Malformed SOS block $i in constraint $k")
                s_i = size(matrices[i], 1)
                for j in eachindex(prefactors)
                    v = vecs[j]
                    length(v) == s_i || error("Vector length mismatch in SOS block $i: $(length(v)) != $s_i")
                    e = prefactors[j]
                    pdeg = iszero(e) ? 0 : Int(Nemo.total_degree(e))
                    vdeg = 0
                    for poly in v
                        if !iszero(poly)
                            dp = Int(Nemo.total_degree(poly))
                            if dp > vdeg
                                vdeg = dp
                            end
                        end
                    end
                    (pdeg + 2 * vdeg <= d3) || error("Weighted SOS degree $(pdeg + 2 * vdeg) exceeds metadata ceiling d3=$d3 in SOS block $i (constraint $k, summand $j)")
                    if Nemo.total_degree(e) == 0
                        c = collect(Nemo.coefficients(e))
                        (length(c) == 0 || (length(c) == 1 && first(c) >= 0)) || error("Verification invariant failed: length(c) == 0 || (length(c) == 1 && first(c) >= 0)")
                    else
                        hasdivisor = false
                        for sw in sos_weights
                            divs, factor = Nemo.divides(e, sw)
                            if divs && Nemo.total_degree(sw) == Nemo.total_degree(e)
                                hasdivisor = true
                                coeffs = collect(Nemo.coefficients(factor))
                                (length(coeffs) == 0 || (length(coeffs) == 1 && first(coeffs) >= 0)) || error("Verification invariant failed: length(coeffs) == 0 || (length(coeffs) == 1 && first(coeffs) >= 0)")
                                break
                            end
                        end
                        (hasdivisor) || error("No valid SOS weight divisor for prefactor in $i!")
                    end
                end
            end

            sos_items = collect(sos_matrices[k])
            sort!(sos_items, by = kv -> -length(kv[2][2][1]))
            sos_partials = Vector{Any}(undef, length(sos_items))
            Threads.@threads :dynamic for idx in eachindex(sos_items)
                i, (prefactors, vecs) = sos_items[idx]
                M_i = matrices[i]
                acc_i = R(0)
                for j in eachindex(prefactors)
                    qf = exact_quadform_split(M_i, vecs[j])
                    acc_i += prefactors[j] * qf
                end
                sos_partials[idx] = acc_i
            end
            for p in sos_partials
                constraint += p
            end
            sos_partials = nothing
            GC.gc()

            s = []
            for y in IterTools.chain((IterTools.subsets(1:k, l) for l=0:2)...)
                push!(s, y)
            end
            for J1_index=1:length(s), J2_index=J1_index:length(s)
                J1, J2 = s[J1_index], s[J2_index]
                if sort(union(J1, J2)) == collect(1:k)
                    i1 = length(J1); i2 = length(J2)
                    f11(a, b) = tr[J1[min(a, i1)], J1[min(b, i1)]]
                    f22(a, b) = tr[J2[min(a, i2)], J2[min(b, i2)]]
                    f12(a, b) = tr[J1[min(a, i1)], J2[min(b, i2)]]
                    if i1 > 0 && i2 > 0
                        ips_poly = [f11(1, 2), f22(1, 2), f12(1, 1), f12(1, 2), f12(2, 1), f12(2, 2)]
                        ips = [R(p) for p in ips_poly]
                    else
                        ips = [R(1) for _ in 1:6]
                        if i1 > 0; ips[1] = R(f11(1, 2))
                        elseif i2 > 0; ips[2] = R(f22(1, 2))
                        end
                    end
                    for lambdaindex in eachindex(irreps)
                        lam = irreps[lambdaindex]
                        haskey(matrices, lam) || error("Missing irrep block $lam")
                        s_mat = size(matrices[lam], 1)
                        zonalmatrix = [R(0) for _=1:s_mat, _=1:s_mat]
                        adm_tups1 = L.admissible_tuples(lam, i1, weven[lambdaindex], d_tensor[lambdaindex])
                        adm_tups2 = L.admissible_tuples(lam, i2, weven[lambdaindex], d_tensor[lambdaindex])
                        zonal = [R(0) for _ in eachindex(adm_tups1), _ in eachindex(adm_tups2)]
                        for (a, (j1, k1)) in enumerate(adm_tups1), (b, (j2, k2)) in enumerate(adm_tups2)
                            zonal[a, b] = ips[1]^j1 * ips[2]^j2 * L.evaluate_zonal_matrix(n, lam, k1, k2, ips, FF=QQ)
                        end
                        for (a, (j1, k1)) in enumerate(adm_tups1), (b, (j2, k2)) in enumerate(adm_tups2)
                            Zaindex = tuple_to_index[lambdaindex][(i1, j1, k1)]
                            Zbindex = tuple_to_index[lambdaindex][(i2, j2, k2)]
                            zv = zonal[a, b]
                            f = (J1 != J2) ? 1//1 : 1//2
                            zonalmatrix[Zaindex, Zbindex] += f * zv
                            zonalmatrix[Zbindex, Zaindex] += f * zv
                        end
                        constraint += LinearAlgebra.dot(zonalmatrix, matrices[lam])
                    end
                end
            end
            if k == 1
                constraint += R(1)
            end
        end
        if !iszero(constraint)
            println(" FAILED! Constraint $k is NOT zero ($(round(tm, digits=1))s)"); flush(stdout)
            return false
        end
        println(" EXACT ZERO! ($(round(tm, digits=1))s) [RSS=$(fmt_rss())]"); flush(stdout)
        GC.gc()
    end

    if zonal_manifest !== nothing
        verify_zonal_dir_exact(n, expected_zonals, zonal_manifest)
    end

    # 5. Check effective objective == Npoints
    obj = QQ(matrices[[0, 0]][1, 1])
    if obj != Npoints
        println("FAILED! Objective $obj != Npoints $Npoints"); flush(stdout)
        return false
    end
    println("Verified that any spherical code with pairwise cosine at most $costheta in dimension $n contains at most $Npoints points.")
    println("TOTAL STREAMING EXACT VERIFY TIME: $(round(time() - t_total, digits=1))s [Final RSS=$(fmt_rss()) | Peak VmHWM=$(fmt_hwm())]")
    flush(stdout)
    return true
end

function main()
    cfg = parse_cli_args(ARGS)
    if cfg.selftest_only
        selftest()
        return
    end
    selftest()
    ok = verify_streaming(cfg.folder;
                          emit_pivots=cfg.emit_pivots,
                          expect_n=cfg.expect_n,
                          expect_costheta=cfg.expect_costheta,
                          expect_objective=cfg.expect_objective,
                          expect_degrees=cfg.expect_degrees,
                          zonal_sha256=cfg.zonal_sha256,
                          require_cold_zonal=cfg.require_cold_zonal,
                          generic_mode=cfg.generic_mode)
    if cfg.generic_mode
        println("FINAL_STREAMING_VERIFY_GENERIC_OK=$ok"); flush(stdout)
    else
        println("FINAL_STREAMING_VERIFY_OK=$ok"); flush(stdout)
    end
    ok || exit(1)
end

main()
