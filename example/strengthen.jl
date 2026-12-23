using TSSOS
using DynamicPolynomials
using Random
using LinearAlgebra

function basis(x)
    basis = Mono[1]
    push!(basis, x...)
    for i = 1:length(x), j = i:length(x)
        push!(basis, x[i]*x[j])
    end
    # for i = 1:length(x), j = i:length(x), k = j:length(x)
    #     push!(basis, x[i]*x[j]*x[k])
    # end
    return basis
end

# Minimizing a random complex quartic polynomial with unit-norm variables
N = 100
t1 = zeros(N)
r1 = zeros(Int, N)
v1 = zeros(N)
t2 = zeros(N)
r2 = zeros(Int, N)
v2 = zeros(N)
t3 = zeros(N)
r3 = zeros(Int, N)
v3 = zeros(N)
t4 = zeros(N)
r4 = zeros(Int, N)
v4 = zeros(N)

n = 10
@complex_polyvar z[1:n]
# P = rand(n+1, n+1)
# Q = rand(n+1, n+1)
# pop = [[1; z]'*((P+P')/2+im*(Q-Q')/2)*[1; z]]
cb = basis(z)
lcb = length(cb)

for i = 3:N
println(i)
Random.seed!(i)
P = rand(lcb, lcb)
Q = rand(lcb, lcb)
pop = [cb'*((P+P')/2+im*(Q-Q')/2)*cb]

t1[i] = @elapsed v1[i],sol,data = complex_tssos(pop, z, 2, nb=n, QUIET=true, TS=false, normality=0)
r1[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
t2[i] = @elapsed v2[i],sol,data = complex_tssos(pop, z, 3, nb=n, QUIET=true, TS=false, normality=0)
r2[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
t3[i] = @elapsed v3[i],sol,data = complex_tssos(pop, z, 2, nb=n, QUIET=true, TS=false, joint_normality=1)
r3[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)

@polyvar x[1:2n]
rf = pop[1](z=>x[1:n]+im*x[n+1:2n])
rpop = [real.(coefficients(rf))'*monomials(rf)]
for i = 1:n
    push!(rpop, 1 - x[i]^2 - x[i+n]^2)
end
t4[i] = @elapsed v4[i],sol,data = tssos(rpop, x, 2, numeq=n, GroebnerBasis=true, QUIET=true, TS=true)
r4[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
end


# Minimizing a random complex quartic polynomial on a unit sphere
N = 100
t1 = zeros(N)
r1 = zeros(Int, N)
v1 = zeros(N)
t2 = zeros(N)
r2 = zeros(Int, N)
v2 = zeros(N)
t3 = zeros(N)
r3 = zeros(Int, N)
v3 = zeros(N)
t4 = zeros(N)
r4 = zeros(Int, N)
v4 = zeros(N)
t5 = zeros(N)
r5 = zeros(Int, N)
v5 = zeros(N)

n = 10
@complex_polyvar z[1:n]
cb = basis(z)
lcb = length(cb)

for i = 1:N
println(i)
Random.seed!(i)
P = rand(lcb, lcb)
Q = rand(lcb, lcb)
pop = [cb'*((P+P')/2+im*(Q-Q')/2)*cb]
push!(pop, 1 - z'*z)

t1[i] = @elapsed v1[i],sol,data = complex_tssos(pop, z, 2, numeq=1, QUIET=true, TS=false, normality=0)
r1[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
# t2[i] = @elapsed v2[i],sol,data = complex_tssos(pop, z, 3, numeq=1, QUIET=true, TS=false, normality=0)
# r2[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
t3[i] = @elapsed v3[i],sol,data = complex_tssos(pop, z, 2, numeq=1, QUIET=true, TS=false, normality=1)
r3[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
t4[i] = @elapsed v4[i],sol,data = complex_tssos(pop, z, 2, numeq=1, QUIET=true, TS=false, joint_normality=1)
r4[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)

@polyvar x[1:2n]
rf = pop[1](z=>x[1:n]+im*x[n+1:2n])
rpop = [real.(coefficients(rf))'*monomials(rf), 1 - sum(x.^2)]
t5[i] = @elapsed v5[i],sol,data = tssos(rpop, x, 2, numeq=1, GroebnerBasis=false, QUIET=true, TS=false)
r5[i] = sum(eigvals(data.moment[1][1]) .> 1e-4)
end

io = open("D:/data/strenpop/results/qs_n10.txt", "w")
write(io, "t1 = $t1\n")
write(io, "r1 = $r1\n")
write(io, "v1 = $v1\n\n")
# write(io, "t2 = $t2\n")
# write(io, "r2 = $r2\n")
# write(io, "v2 = $v2\n\n")
write(io, "t3 = $t3\n")
write(io, "r3 = $r3\n")
write(io, "v3 = $v3\n\n")
write(io, "t4 = $t4\n")
write(io, "r4 = $r4\n")
write(io, "v4 = $v4\n\n")
write(io, "t5 = $t5\n")
write(io, "r5 = $r5\n")
write(io, "v5 = $v5")
close(io)


# Minimizing a random complex quartic polynomial with CS on multi-spheres
N = 100
t1 = zeros(N)
r1 = zeros(Int, N)
v1 = zeros(N)
t2 = zeros(N)
r2 = zeros(Int, N)
v2 = zeros(N)
t3 = zeros(N)
r3 = zeros(Int, N)
v3 = zeros(N)
t4 = zeros(N)
r4 = zeros(Int, N)
v4 = zeros(N)
t5 = zeros(N)
r5 = zeros(Int, N)
v5 = zeros(N)

l = 5
n = 4l + 2
@complex_polyvar z[1:n]
for i = 1:N
println(i)
Random.seed!(i)
f = 0
for i = 1:l
    cb = basis(z[4i-3:4i+2])
    lcb = length(cb)
    P = rand(lcb, lcb)
    Q = rand(lcb, lcb)
    f += cb'*((P+P')/2+im*(Q-Q')/2)*cb
end
pop = [f]
for i = 1:l
    push!(pop, 1 - z[4i-3:4i+2]'*z[4i-3:4i+2])
end

t1[i] = @elapsed v1[i],sol,data = complex_cs_tssos(pop, z, 2, numeq=l, QUIET=true, TS=false, normality=0)
r1[i] = maximum([sum(eigvals(data.moment[i][1]) .> 1e-4) for i = 1:l])
t2[i] = @elapsed v2[i],sol,data = complex_cs_tssos(pop, z, 3, numeq=l, QUIET=true, TS=false, normality=0)
r2[i] = maximum([sum(eigvals(data.moment[i][1]) .> 1e-4) for i = 1:l])
t3[i] = @elapsed v3[i],sol,data = complex_cs_tssos(pop, z, 2, numeq=l, QUIET=true, TS=false, normality=1)
r3[i] = maximum([sum(eigvals(data.moment[i][1]) .> 1e-4) for i = 1:l])
t4[i] = @elapsed v4[i],sol,data = complex_cs_tssos(pop, z, 2, numeq=l, QUIET=true, TS=false, joint_normality=1)
r4[i] = maximum([sum(eigvals(data.moment[i][1]) .> 1e-4) for i = 1:l])

@polyvar x[1:2n]
rf = pop[1](z=>x[1:n]+im*x[n+1:2n])
rpop = [real.(coefficients(rf))'*monomials(rf)]
for i = 1:l
    push!(rpop, 1 - sum(x[4i-3:4i+2].^2) - sum(x[n+4i-3:n+4i+2].^2))
end
t5[i] = @elapsed v5[i],sol,data = cs_tssos(rpop, x, 2, numeq=l, QUIET=true, TS=false, solution=false)
r5[i] = maximum([sum(eigvals(data.moment[i][1]) .> 1e-4) for i = 1:l])
end

io = open("D:/data/strenpop/results/sqs_n22.txt", "w")
write(io, "t1 = $t1\n")
write(io, "r1 = $r1\n")
write(io, "v1 = $v1\n\n")
write(io, "t2 = $t2\n")
write(io, "r2 = $r2\n")
write(io, "v2 = $v2\n\n")
write(io, "t3 = $t3\n")
write(io, "r3 = $r3\n")
write(io, "v3 = $v3\n\n")
write(io, "t4 = $t4\n")
write(io, "r4 = $r4\n")
write(io, "v4 = $v4\n\n")
write(io, "t5 = $t5\n")
write(io, "r5 = $r5\n")
write(io, "v5 = $v5")
close(io)


# The AC-OPF problem
include("D:/Programs/TSSOS/example/modelopf.jl")
cd("D:/Programs/PolyOPF/pglib")
silence()

case = "pglib_opf_case30_as"
AC = 803.13
opfdata = parse_file(case * ".m")
model = pop_opf_com_vol(opfdata, normal=true, AngleCons=true, LineLimit=true)
n = model.n
m = model.m
numeq = model.numeq
pop = model.pop
mc = maximum(abs.(pop[1].coe))
pop[1].coe = pop[1].coe/mc

t = @elapsed begin
opt,_,popd = complex_cs_tssos(pop, n, "min", numeq=numeq, QUIET=true, normality=0, CS="MF", TS="block")
end
opt *= mc
mb = maximum(maximum.([maximum.(bs) for bs in popd.blocksize])) # maximal block size
gap = (AC-opt)*100/AC # optimality gap
println("n = $n, m = $m")
println("opt = $opt, time = $t, mb = $mb, gap = $gap%")

t = @elapsed begin
opt,_,popd = complex_cs_tssos(pop, n, "min", numeq=numeq, QUIET=true, normality=1, CS="MF", TS="block")
end
opt *= mc
mb = maximum(maximum.([maximum.(bs) for bs in popd.blocksize])) # maximal block size
gap = (AC-opt)*100/AC # optimality gap
println("n = $n, m = $m")
println("opt = $opt, time = $t, mb = $mb, gap = $gap%")
