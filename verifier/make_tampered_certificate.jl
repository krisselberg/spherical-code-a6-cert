# Generate three adversarial fail-closed tamper copies of an exact rational certificate directory:
#   1) PSD tamper: subtract (1//1000000) * I from dense_sos2_1.txt
#   2) Residual tamper (small entry): add +(1//1000000) to entry [1, 1] of dense_sos1.txt (preserves PD, violates Constraint 1)
#   3) Big-entry >200-bit SOS4 tamper: perturb one >200-bit rational entry symmetrically in a dense_sos4_* block
#      by +(1//10^30) (preserves symmetry and strict PD, exercises the global-LCM Z path on Constraint 4)
#
# Usage:
#   julia make_tampered_certificate.jl <src_proof_dir> <out_base_dir>

function perturb_dense_file(src::String, dst::String, delta::Rational{BigInt}; all_diag::Bool=false)
    lines = readlines(src)
    dims = parse.(Int, split(lines[1]))
    nrows = dims[1]
    out = String[lines[1]]
    for i in 1:nrows
        vals = [parse(Rational{BigInt}, t) for t in split(lines[i + 1])]
        if all_diag
            vals[i] += delta
        elseif i == 1
            vals[1] += delta
        end
        push!(out, join([string(numerator(v), "//", denominator(v)) for v in vals], " "))
    end
    write(dst, join(out, "\n") * "\n")
end

function is_big_tok(tok::AbstractString)
    if occursin("//", tok)
        parts = split(tok, "//")
        return length(lstrip(parts[1], '-')) > 61 || length(parts[2]) > 61
    end
    return length(lstrip(tok, '-')) > 61
end

function find_smallest_sos4_with_big_entry(src_dir::String)
    cands = Tuple{Int, String}[]
    for f in sort(readdir(src_dir))
        if startswith(f, "dense_sos4_") && endswith(f, ".txt")
            push!(cands, (filesize(joinpath(src_dir, f)), f))
        end
    end
    sort!(cands)
    for (_, f) in cands
        lines = readlines(joinpath(src_dir, f))
        dims = parse.(Int, split(lines[1]))
        nrows = dims[1]
        for i in 1:nrows
            toks = split(lines[i + 1])
            for j in i:nrows
                if is_big_tok(toks[j])
                    return f, i, j
                end
            end
        end
    end
    error("No >200-bit entry found in any dense_sos4_*.txt block in $src_dir")
end

function perturb_single_entry_sym(src::String, dst::String, ti::Int, tj::Int, delta::Rational{BigInt})
    lines = readlines(src)
    dims = parse.(Int, split(lines[1]))
    nrows = dims[1]
    out = String[lines[1]]
    for i in 1:nrows
        toks = split(lines[i + 1])
        if i == ti || i == tj
            vals = [parse(Rational{BigInt}, t) for t in toks]
            if i == ti
                vals[tj] += delta
            end
            if ti != tj && i == tj
                vals[ti] += delta
            end
            push!(out, join([string(numerator(v), "//", denominator(v)) for v in vals], " "))
        else
            push!(out, lines[i + 1])
        end
    end
    write(dst, join(out, "\n") * "\n")
end

function make_symlink_copy(src_dir::String, dst_dir::String, target_file::String, writer_fn)
    rm(dst_dir, recursive=true, force=true)
    mkpath(dst_dir)
    for f in readdir(src_dir)
        s = abspath(joinpath(src_dir, f))
        d = joinpath(dst_dir, f)
        if f == target_file
            writer_fn(s, d)
        else
            symlink(s, d)
        end
    end
end

if length(ARGS) < 2
    error("Usage: julia make_tampered_certificate.jl <src_proof_dir> <out_base_dir>")
end
src = ARGS[1]
out_base = ARGS[2]

make_symlink_copy(src, joinpath(out_base, "proof_adv_pd"), "dense_sos2_1.txt",
                  (s, d) -> perturb_dense_file(s, d, Rational{BigInt}(-1, 1000000); all_diag=true))
println("Created tampered copy $(joinpath(out_base, "proof_adv_pd")) (dense_sos2_1.txt diag -1//1000000)")

make_symlink_copy(src, joinpath(out_base, "proof_adv_res"), "dense_sos1.txt",
                  (s, d) -> perturb_dense_file(s, d, Rational{BigInt}(1, 1000000); all_diag=false))
println("Created tampered copy $(joinpath(out_base, "proof_adv_res")) (dense_sos1.txt [1,1] +1//1000000)")

sos4_file, bi, bj = find_smallest_sos4_with_big_entry(src)
delta_big = Rational{BigInt}(1, big(10)^30)
make_symlink_copy(src, joinpath(out_base, "proof_adv_big_sos4"), sos4_file,
                  (s, d) -> perturb_single_entry_sym(s, d, bi, bj, delta_big))
println("Created tampered copy $(joinpath(out_base, "proof_adv_big_sos4")) ($sos4_file [$bi,$bj] >200-bit entry +1//10^30)")
