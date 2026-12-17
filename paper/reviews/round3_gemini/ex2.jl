import MultiDimensionalBisectionMethod as MDBM

const γ, β = 20.0, 3.0

function cstr_state(Da, B, x1)
x2 = B * x1 / (1 + β)
d = 1 + x2 / γ
E = exp(x2 / d)
Ep = E / d^2
g = -x1 + Da * (1 - x1) * E
J11, J12 = -1 - Da * E, Da * (1 - x1) * Ep
J21, J22 = -B * Da * E, -(1 + β) + B * Da * (1 - x1) * Ep
return g, J11 + J22, J11 * J22 - J12 * J21
end

box = (:Da => 0.01:0.05:0.41, :B => 8.0:2.0:24.0, :x1 => 0.05:0.1:0.95)
fold = MDBM.solve!(MDBM.MDBMProblem((Da, B, x1) -> (s = cstr_state(Da, B, x1); (s[1], s[3])), box), 40;
abstol=(1e-4, 1e-2, 1e-3), refinementratio=0.5, selection=:count, verbosity=0)
hopf = MDBM.solve!(MDBM.MDBMProblem((Da, B, x1) -> (s = cstr_state(Da, B, x1); (s[1], s[2])), box;
constraint=(Da, B, x1) -> cstr_state(Da, B, x1)[3]), 40;
abstol=(1e-4, 1e-2, 1e-3), refinementratio=0.5, selection=:count, verbosity=0)

# Independent check: plug computed x2 = B*x1/(1+β) into exact parametric formulas
function check_cstr(prob, ishopf)
Da, B, x1 = MDBM.getinterpolatedsolution(prob)
maximum(eachindex(Da)) do i
x2 = B[i] * x1[i] / (1 + β)
ϕ = 1 / (1 + x2 / γ)^2
x1_ex = ishopf ? 1 - 1 / ((1 + β) * (x2 * ϕ - 1)) : 1 - 1 / (x2 * ϕ)
B_ex = (1 + β) * x2 / x1_ex
Da_ex = (x1_ex / (1 - x1_ex)) * exp(-x2 / (1 + x2 / γ))
max(abs(Da[i] - Da_ex), abs(B[i] - B_ex) / 100, abs(x1[i] - x1_ex))
end
end
println("CSTR fold max err = ", round(check_cstr(fold, false); sigdigits=3),
", Hopf max err = ", round(check_cstr(hopf, true); sigdigits=3))
