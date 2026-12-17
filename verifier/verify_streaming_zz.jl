using LasserreSphericalCodes, ClusteredLowRankSolver, LinearAlgebra, IterTools, Random, SHA
const L = LasserreSphericalCodes
const CLRS = ClusteredLowRankSolver
const Nemo = CLRS.Nemo
const QQ = CLRS.QQ
const ZZ = CLRS.ZZ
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
        expected_sos_total = sum(length, canon_sos) # 1 + 2 + 15 + 60 = 78
        expected_dense_total = length(irreps) + expected_sos_total
        expected_file_count = 2 * expected_dense_total + expected_sos_total + 1 # 355 for d1=14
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

@inline function is_big_rat(val::Rational{BigInt})
    return Base.ndigits(denominator(val), base=2) > 200 || Base.ndigits(abs(numerator(val)), base=2) > 200
end

function poly_den_lcm(p::Nemo.QQMPolyRingElem)
    d = ZZ(1)
    for c in Nemo.coefficients(p)
        den = Nemo.denominator(c)
        if den != 1
            d = Nemo.lcm(d, den)
        end
    end
    return d
end

function poly_to_zz_terms(p::Nemo.QQMPolyRingElem, D::Nemo.ZZRingElem, nvars_R::Int)
    out = Tuple{UInt64, Nemo.ZZRingElem}[]
    for (c, ev) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
        iszero(c) && continue
        cz = Nemo.numerator(c) * Nemo.divexact(D, Nemo.denominator(c))
        push!(out, (pack_ev(ev, nvars_R), cz))
    end
    return out
end

function poly_to_zz_poly(p::Nemo.QQMPolyRingElem, D::Nemo.ZZRingElem, Rzz)
    ctx = Nemo.MPolyBuildCtx(Rzz)
    for (c, ev) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
        iszero(c) && continue
        cz = Nemo.numerator(c) * Nemo.divexact(D, Nemo.denominator(c))
        Nemo.push_term!(ctx, cz, ev)
    end
    return Nemo.finish(ctx)
end

# Bit-exact evaluation of sum_j prefactors[j] * (vecs[j]^T * M * vecs[j])
# Splits M == M_small + M_big:
#   - M_small (<=200-bit rationals) via fast FLINT (Pt * V_small) * Pt^T -> QQMPolyRingElem
#   - M_big (>200-bit rationals, cleared by exact global L_M) via ZERO-GCD FLINT ZZ accumulation -> (Dict{UInt64, ZZRingElem}, D_block)
# Exact mathematical identity:
#   sum_j prefactors[j] * (vecs[j]^T M vecs[j]) == p_small + (sum_{k} big_zz[k] * x^k) / (L_M * D_block)
function eval_sos_block_zz(M::Matrix{Rational{BigInt}}, prefactors, vecs, L_M::Nemo.ZZRingElem, R, Rzz, nvars_R::Int)
    s = size(M, 1)
    has_small = false
    V_small = CLRS.zero_matrix(QQ, s, s)
    pair_zz_map = Dict{Tuple{Int,Int}, Nemo.ZZRingElem}()
    active_idx = Set{Int}()
    for j in 1:s, i in 1:s
        val = M[i, j]
        iszero(val) && continue
        if is_big_rat(val)
            num_z = ZZ(numerator(val))
            den_z = ZZ(denominator(val))
            n_scaled = num_z * Nemo.divexact(L_M, den_z)
            key = i <= j ? (i, j) : (j, i)
            if haskey(pair_zz_map, key)
                Nemo.add!(pair_zz_map[key], pair_zz_map[key], n_scaled)
            else
                pair_zz_map[key] = n_scaled
            end
            push!(active_idx, i); push!(active_idx, j)
        else
            V_small[i, j] = QQ(val)
            has_small = true
        end
    end

    p_small = R(0)
    if has_small
        for jj in eachindex(prefactors)
            v = vecs[jj]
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
            np == 0 && continue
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
            p_small += prefactors[jj] * Nemo.finish(ctx)
        end
    end

    big_zz = Dict{UInt64, Nemo.ZZRingElem}()
    D_block = ZZ(1)
    if !isempty(pair_zz_map)
        pairs_vec = [(a, b, nz) for ((a, b), nz) in pair_zz_map if !iszero(nz)]
        if !isempty(pairs_vec)
            D_pres = Vector{Nemo.ZZRingElem}(undef, length(prefactors))
            D_vs = Vector{Nemo.ZZRingElem}(undef, length(prefactors))
            for jj in eachindex(prefactors)
                D_pres[jj] = poly_den_lcm(prefactors[jj])
                dv = ZZ(1)
                v = vecs[jj]
                for a in active_idx
                    dv = Nemo.lcm(dv, poly_den_lcm(v[a]))
                end
                D_vs[jj] = dv
                D_block = Nemo.lcm(D_block, D_pres[jj] * dv * dv)
            end
            for jj in eachindex(prefactors)
                v = vecs[jj]
                dv = D_vs[jj]
                dpre = D_pres[jj]
                mult_j = Nemo.divexact(D_block, dpre * dv * dv)
                v_zz = Dict{Int, Nemo.ZZMPolyRingElem}()
                for a in active_idx
                    v_zz[a] = poly_to_zz_poly(v[a], dv, Rzz)
                end
                acc_qf = Dict{UInt64, Nemo.ZZRingElem}()
                for (a, b, N_ab) in pairs_vec
                    p_ab = v_zz[a] * v_zz[b]
                    for (c_zz, ev) in zip(Nemo.coefficients(p_ab), Nemo.exponent_vectors(p_ab))
                        iszero(c_zz) && continue
                        k2 = pack_ev(ev, nvars_R)
                        if haskey(acc_qf, k2)
                            Nemo.addmul!(acc_qf[k2], c_zz, N_ab)
                        else
                            acc_qf[k2] = c_zz * N_ab
                        end
                    end
                end
                pre_terms = poly_to_zz_terms(prefactors[jj], dpre, nvars_R)
                for (kp, cp) in pre_terms
                    cp_scaled = cp * mult_j
                    iszero(cp_scaled) && continue
                    for (kq, cq) in acc_qf
                        iszero(cq) && continue
                        ksum = kp + kq
                        if haskey(big_zz, ksum)
                            Nemo.addmul!(big_zz[ksum], cp_scaled, cq)
                        else
                            big_zz[ksum] = cp_scaled * cq
                        end
                    end
                end
            end
        end
    end
    return p_small, big_zz, D_block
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
    length(args) >= 1 || error("Usage: julia verify_streaming_zz.jl <proof_dir|--selftest-only> --zonal-sha256=<manifest> --expect-n=<int> --expect-costheta=<p//q> --expect-objective=<p//q> --expect-degrees=<d1,d2,d3> [--require-cold-zonal] [--emit-pivots=<out.json>] [--generic-mode]")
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
    Rzz, _ = Nemo.polynomial_ring(ZZ, 6)
    v1 = [x[1]^2 + 3//5*x[2] - 1//2, x[3]*x[4] + 5//7*x[5]^2, x[6]^3 - 2//3*x[1]*x[6], x[2]*x[5] + 1//3]
    v2 = [x[2]^2 - 1//7*x[1] + 2//3, x[4]*x[5] + 3//11*x[6]^2, x[1]^3 + 1//2*x[3]*x[4], x[5]*x[6] - 1//5]
    pre = [1//3 * (x[1] + 1) * (1//2 - x[1]), 2//5 * (x[2] + 1) * (1//2 - x[2])]
    s = length(v1)
    M = [Rational{BigInt}(rand(-50:50), big(10)^24) for _ in 1:s, _ in 1:s]
    M = (M + transpose(M)) .// 2
    D_base = big(10)^2000 + 13
    M[2, 3] = Rational{BigInt}(big(10)^2000 + 7, D_base)
    M[3, 2] = M[2, 3]
    M[1, 4] = Rational{BigInt}(-big(7)^900, D_base * 3)
    M[4, 1] = M[1, 4]
    M[2, 2] = Rational{BigInt}(big(10)^1800 + 19, D_base * 5)
    L_M = ZZ(1)
    for val in M
        if is_big_rat(val)
            L_M = Nemo.lcm(L_M, ZZ(denominator(val)))
        end
    end
    r_stock = pre[1] * LinearAlgebra.dot(v1, M * v1) + pre[2] * LinearAlgebra.dot(v2, M * v2)
    p_small, big_zz, D_block = eval_sos_block_zz(M, pre, [v1, v2], L_M, R, Rzz, 6)
    L_tot = L_M * D_block
    diff_small = p_small - r_stock
    sm_dict = Dict{UInt64, Nemo.QQFieldElem}()
    for (c, ev) in zip(Nemo.coefficients(diff_small), Nemo.exponent_vectors(diff_small))
        sm_dict[pack_ev(ev, 6)] = c
    end
    all_keys = union(keys(sm_dict), keys(big_zz))
    for k in all_keys
        sc = get(sm_dict, k, QQ(0))
        bz = get(big_zz, k, ZZ(0))
        (Nemo.numerator(sc) * L_tot + bz * Nemo.denominator(sc) == 0) || error("SELFTEST MISMATCH at key $k!")
    end
    sm_bad = copy(sm_dict)
    k0 = first(all_keys)
    sm_bad[k0] = get(sm_bad, k0, QQ(0)) + QQ(1, big(10)^9)
    (Nemo.numerator(sm_bad[k0]) * L_tot + get(big_zz, k0, ZZ(0)) * Nemo.denominator(sm_bad[k0]) != 0) || error("SELFTEST FAIL-CLOSED BROKEN!")
    M_asym = CLRS.zero_matrix(QQ, 2, 2)
    M_asym[1, 1] = QQ(1); M_asym[2, 2] = QQ(1); M_asym[1, 2] = QQ(-1000); M_asym[2, 1] = QQ(0)
    (!is_exact_symmetric(M_asym)) || error("SELFTEST ASYMMETRY REJECTION BROKEN!")
    # Inventory rejection (missing irrep AND extra non-canonical SOS block)
    inv_rejected = false
    try
        validate_block_inventory(Dict([0, 0] => 1), Dict([0, 0] => 1), [Dict(:s1 => 1), Dict(:s2 => 1), Dict(:s3 => 1), Dict(:s4 => 1)], [[0, 0], [1, 0]])
    catch
        inv_rejected = true
    end
    (inv_rejected) || error("SELFTEST INVENTORY REJECTION BROKEN!")
    # Canonical 78-SOS + extra 79th-SOS rejection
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
    # Metadata validator: exact 2 lines, rejects blank 3rd line, bad header, bad fields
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
    # CLI duplicate-flag, missing-zonal-manifest, and missing-binding rejection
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
    # Cold-mode pre-existing cache/ and forged pinned-manifest rejection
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
    println("SELFTEST eval_sos_block_zz BIT-EXACT + SYMMETRY + CANONICAL-INVENTORY + METADATA + CLI + PINNED-MANIFEST + COLD-CACHE + FAIL-CLOSED PASSED!"); flush(stdout)
end

function verify_streaming_zz(foldername::String;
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
    rings_zz = [Nemo.polynomial_ring(ZZ, max(1, binomial(i, 2)))[1] for i=1:4]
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

    # Pre-pass objective & transform & irrep-dimension gates (fail fast before expensive Cholesky)
    raw_obj = matrices[[0, 0]][1, 1]
    if !generic_mode
        (raw_obj == QQ(Npoints)) || error("Raw trivial objective mismatch: dense_[0,0][1,1]=$raw_obj != metadata Npoints=$Npoints")
        for k in keys(transformations)
            is_exact_identity(transformations[k]) || error("Release mode requires exact identity transforms; non-identity transform found on block $k")
        end
    end
    println("Loaded $(length(matrices)) dense blocks + $(sum(length, sos_matrices)) SOS polys ($file_count files, canonical inventory exact) in $(round(t_load, digits=1))s [RSS=$(fmt_rss())]"); flush(stdout)

    # Pre-pass zonal cache authentication gate (rejects poisoned/unauthenticated ambient cache immediately)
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

    # 2b. Compute exact global LCM L_M of all big denominators across all matrices
    L_M = ZZ(1)
    t_lcm = @elapsed begin
        seen_dens = Set{BigInt}()
        for m in values(matrices)
            for val in m
                iszero(val) && continue
                if is_big_rat(val)
                    d = denominator(val)
                    if !(d in seen_dens)
                        push!(seen_dens, d)
                        L_M = Nemo.lcm(L_M, ZZ(d))
                    end
                end
            end
        end
    end
    println("Computed exact global big-denominator LCM L_M ($(Base.ndigits(BigInt(L_M))) digits) in $(round(t_lcm, digits=2))s [RSS=$(fmt_rss())]"); flush(stdout)

    # 3. Zonal matrices (cold generation ONLY when cache is empty; skip compute_PS when all required
    #    files are already authenticated against --zonal-sha256, because evaluate_zonal_matrix reads only
    #    cache/zonalstore/$n/ and compute_PS would otherwise regenerate ~117 GiB of unused pol-2-* integrands)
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

    # 4. Exact polynomial constraints k = 1..4 (100% bit-exact over QQ[x_1..x_m], zero big-GCDs on cleared large entries!)
    for k = 1:4
        println("Checking exact polynomial constraint $k/4..."); flush(stdout)
        tm = @elapsed begin
            tr::Matrix{Any} = representatives[k + 1]
            R = rings[k]
            Rzz = rings_zz[k]
            nvars_R = Nemo.nvars(R)
            x = Nemo.gens(R)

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

            # Verbatim prefactor divisibility, nonnegativity, dimension, and weighted degree ceiling d3 checks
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

            constraint_small = R(0)
            total_big_zz = Dict{UInt64, Nemo.ZZRingElem}()
            D_global = ZZ(1)

            function merge_big!(dst::Dict{UInt64, Nemo.ZZRingElem}, D_dst::Nemo.ZZRingElem, src::Dict{UInt64, Nemo.ZZRingElem}, D_src::Nemo.ZZRingElem)
                isempty(src) && return D_dst
                D_new = Nemo.lcm(D_dst, D_src)
                if D_new != D_dst
                    m_dst = Nemo.divexact(D_new, D_dst)
                    for (kk, vv) in dst
                        dst[kk] = vv * m_dst
                    end
                end
                m_src = Nemo.divexact(D_new, D_src)
                for (kk, vv) in src
                    iszero(vv) && continue
                    if haskey(dst, kk)
                        Nemo.addmul!(dst[kk], vv, m_src)
                    else
                        dst[kk] = vv * m_src
                    end
                end
                return D_new
            end

            sos_items = collect(sos_matrices[k])
            sort!(sos_items, by = kv -> -length(kv[2][2][1]))
            batch_sz = (k == 4) ? 12 : length(sos_items)
            n_items = length(sos_items)
            for bstart in 1:batch_sz:n_items
                bend = min(n_items, bstart + batch_sz - 1)
                batch = sos_items[bstart:bend]
                results = Vector{Any}(undef, length(batch))
                t_b = @elapsed Threads.@threads :dynamic for bi in eachindex(batch)
                    i, (prefactors, vecs) = batch[bi]
                    results[bi] = eval_sos_block_zz(matrices[i], prefactors, vecs, L_M, R, Rzz, nvars_R)
                end
                for (ps, bzz, db) in results
                    constraint_small += ps
                    D_global = merge_big!(total_big_zz, D_global, bzz, db)
                end
                results = nothing
                GC.gc()
                if k == 4
                    println("  [C4] SOS batch $bstart..$bend / $n_items done in $(round(t_b, digits=1))s (|big_terms|=$(length(total_big_zz)), D_digits=$(Base.ndigits(BigInt(D_global)))) [RSS=$(fmt_rss())]"); flush(stdout)
                end
            end

            # Zonal operator A_2(K)(S) — verbatim verification.jl, with zero-GCD ZZ split!
            t_zon = @elapsed begin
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
                            M_lam = matrices[lam]
                            s_mat = size(M_lam, 1)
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
                            z_big = Dict{UInt64, Nemo.ZZRingElem}()
                            D_z = ZZ(1)
                            for b in 1:s_mat, a in 1:s_mat
                                val = M_lam[a, b]
                                iszero(val) && continue
                                zp = zonalmatrix[a, b]
                                iszero(zp) && continue
                                if is_big_rat(val)
                                    D_z = Nemo.lcm(D_z, poly_den_lcm(zp))
                                else
                                    constraint_small += zp * QQ(val)
                                end
                            end
                            for b in 1:s_mat, a in 1:s_mat
                                val = M_lam[a, b]
                                iszero(val) && continue
                                is_big_rat(val) || continue
                                zp = zonalmatrix[a, b]
                                iszero(zp) && continue
                                N_ab = ZZ(numerator(val)) * Nemo.divexact(L_M, ZZ(denominator(val)))
                                for (k2, cz) in poly_to_zz_terms(zp, D_z, nvars_R)
                                    if haskey(z_big, k2)
                                        Nemo.addmul!(z_big[k2], cz, N_ab)
                                    else
                                        z_big[k2] = cz * N_ab
                                    end
                                end
                            end
                            D_global = merge_big!(total_big_zz, D_global, z_big, D_z)
                        end
                    end
                end
            end
            if k == 4
                println("  [C4] Zonal operator done in $(round(t_zon, digits=1))s (D_global digits=$(Base.ndigits(BigInt(D_global)))) [RSS=$(fmt_rss())]"); flush(stdout)
            end
            if k == 1
                constraint_small += R(1)
            end

            # Exact zero check over QQ[x_1..x_m]: small[k2] + total_big_zz[k2] / (L_M * D_global) == 0
            L_total = L_M * D_global
            sm_dict = Dict{UInt64, Nemo.QQFieldElem}()
            for (c, ev) in zip(Nemo.coefficients(constraint_small), Nemo.exponent_vectors(constraint_small))
                iszero(c) && continue
                sm_dict[pack_ev(ev, nvars_R)] = c
            end
            all_keys = union(keys(sm_dict), keys(total_big_zz))
            is_exact_zero = true
            for k2 in all_keys
                sc = get(sm_dict, k2, QQ(0))
                bz = get(total_big_zz, k2, ZZ(0))
                if Nemo.numerator(sc) * L_total + bz * Nemo.denominator(sc) != 0
                    is_exact_zero = false
                    break
                end
            end
            if !is_exact_zero
                println(" FAILED! Constraint $k is NOT zero!"); flush(stdout)
                return false
            end
        end
        println("  Constraint $k/4: EXACT ZERO! ($(round(tm, digits=1))s) [RSS=$(fmt_rss())]"); flush(stdout)
        GC.gc()
    end

    # Post-evaluation TOCTOU zonal integrity re-check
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
    println("TOTAL STREAMING ZZ EXACT VERIFY TIME: $(round(time() - t_total, digits=1))s [Final RSS=$(fmt_rss()) | Peak VmHWM=$(fmt_hwm())]")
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
    ok = verify_streaming_zz(cfg.folder;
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
