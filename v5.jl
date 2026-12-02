using JuMP
using Gurobi
import MathOptInterface as MOI

# ==========================================
# 1. LECTURE DE L'INSTANCE
# ==========================================
function load_instance(filepath)
    lines = readlines(filepath)
    filter!(x -> strip(x) != "", lines)

    O_len        = parse(Int, lines[1])
    nb_tournees  = parse(Int, lines[2])
    capacite     = parse(Int, lines[3])
    opt_sessions = parse(Int, lines[4])

    R   = 1:nb_tournees
    M   = Dict{Int, UnitRange{Int}}()
    v   = Dict{Int, Dict{Int, Float64}}()

    for i in 5:length(lines)
        parts = split(strip(lines[i]), ":")
        if length(parts) >= 2
            r        = parse(Int, strip(parts[1]))
            val_strs = split(parts[2], ",", keepempty=false)

            v_list = Float64[]
            for val_str in val_strs
                val_clean = strip(val_str)
                if val_clean != ""
                    val = parse(Float64, val_clean)
                    if val > 0.0
                        push!(v_list, val)
                    end
                end
            end

            M[r] = 1:length(v_list)
            v[r] = Dict(j => v_list[j] for j in 1:length(v_list))
        end
    end

    return nb_tournees, O_len, capacite, opt_sessions, R, M, v
end

# ==========================================
# 2. CHARGEMENT
# ==========================================
nb_tournees, O_len, capacite, opt_sessions, R, M, v =
    load_instance("compacte/instanceChunk_1_O40_R40_C205_opt_1.txt")
O_set = 1:O_len

# ==========================================
# 3. PARAMÈTRES DÉRIVÉS
# ==========================================
m_max = maximum(length(M[r]) for r in R)
K_max = opt_sessions * O_len   # capacité réelle : opt_sessions cycles × O_len bacs
L_max = opt_sessions

L_star = sum(v[r][j] for r in R for j in M[r]) / O_len

# Référence naïve : item j de la tournée r → position j → bac ((j-1) % O_len) + 1
L_naive = zeros(Float64, O_len)
for r in R
    for j in M[r]
        bac = ((j - 1) % O_len) + 1
        L_naive[bac] += v[r][j]
    end
end
MAD_naive = sum(abs(L_naive[k] - L_star) for k in O_set) / O_len

println("="^54)
println("  PARAMÈTRES DE L'INSTANCE")
println("="^54)
println("Sorties physiques (Bacs) : $O_len")
println("Tournées à traiter       : $nb_tournees")
println("Capacité d'un bac        : $capacite")
println("Sessions optimales       : $opt_sessions")
println("-"^54)
println("Objets max (m_max)       : $m_max")
println("K_max                    : $K_max  ($opt_sessions sessions × $O_len bacs)")
println("Charge cible (L*)        : $(round(L_star, digits=2))")
println("MAD naïf (référence)     : $(round(MAD_naive, digits=2))")
println("="^54)

# ==========================================
# 4. FONCTIONS PASSE 1 / PASSE 2
# ==========================================
bac_p1(k) = div(k - 1, O_len) + 1
bac_p2(k) = mod(k - 1, O_len) + 1

# ==========================================
# 5. FENÊTRAGE DYNAMIQUE (ratio³)
# ==========================================
function categorie(m_r, O_len)
    if m_r <= O_len         return "petite"
    elseif m_r <= 3*O_len   return "moyenne"
    elseif m_r <= 6*O_len   return "grande"
    else                    return "très grande"
    end
end

function window_size(m_r, O_len, K_max, m_max)
    lignes_min = ceil(Int, m_r / O_len)
    lignes_max = div(K_max, O_len)    # = opt_sessions

    if m_r <= O_len
        lignes = 1
    else
        ratio            = m_r / m_max
        lignes_restantes = lignes_max - lignes_min
        bonus            = ceil(Int, lignes_restantes * ratio^3)
        lignes           = lignes_min + bonus
    end

    return min(max(lignes, lignes_min), lignes_max) * O_len
end

function appliquer_fenetrage!(x, R, M, O_len, K_max, m_max)
    P                 = Dict{Int, Int}()
    variables_fixees  = 0
    variables_totales = sum(length(M[r]) * K_max for r in R)

    println("\n=== FENÊTRAGE DES TOURNÉES ===")
    for r in R
        m_r  = length(M[r])
        P[r] = window_size(m_r, O_len, K_max, m_max)
        println("Tournée $r | taille=$m_r | $(categorie(m_r,O_len)) | fenêtre=1:$(P[r])")

        for j in M[r]
            k_min   = j
            k_max_j = K_max - (m_r - j)
            for k in 1:K_max
                if k > P[r] || k < k_min || k > k_max_j
                    fix(x[r, j, k], 0.0; force=true)
                    variables_fixees += 1
                end
            end
        end
    end

    println("\n[Fenêtrage] $variables_fixees / $variables_totales variables éliminées")
    println("[Fenêtrage] $(variables_totales - variables_fixees) variables actives")
    return P
end

# ==========================================
# 6. MODÈLE GUROBI
# ==========================================
model = Model(Gurobi.Optimizer)
set_time_limit_sec(model, 300.0)
set_optimizer_attribute(model, "MIPGap", 1e-4)

@variable(model, x[r in R, j in M[r], k in 1:K_max], Bin)
@variable(model, L[k in O_set] >= 0)
@variable(model, z[k in O_set] >= 0)

P = appliquer_fenetrage!(x, R, M, O_len, K_max, m_max)

# ==========================================
# 7. OBJECTIF
# ==========================================
@objective(model, Min, (1 / O_len) * sum(z[k] for k in O_set))

# ==========================================
# 9. CONTRAINTES
# ==========================================

# (1) Linéarisation MAD
@constraint(model, [k in O_set], L[k] - L_star <=  z[k])
@constraint(model, [k in O_set], L[k] - L_star >= -z[k])

# (2) Affectation unique
for r in R
    for j in M[r]
        @constraint(model, sum(x[r, j, k] for k in 1:P[r]) == 1)
    end
end

# (3) Une tournée n'utilise pas deux fois la même position
for r in R
    for k in 1:P[r]
        @constraint(model, sum(x[r, j, k] for j in M[r]) <= 1)
    end
end

# (4) Respect de l'ordre strictement croissant
for r in R
    m_r = length(M[r])
    for j in 1:(m_r - 1)
        @constraint(model,
            1 + sum(k * x[r, j, k] for k in 1:P[r]) <=
                sum(k * x[r, j+1, k] for k in 1:P[r])
        )
    end
end

# (5) Charges par bacs physiques — sommation sur tous les cycles (modulo)
@constraint(model, [k in O_set],
    sum(v[r][j] * x[r, j, k + O_len * (l - 1)]
        for r in R, j in M[r], l in 1:L_max) == L[k]
)

# ==========================================
# 10. RÉSOLUTION
# ==========================================
println("\n⏳ Résolution en cours...")
optimize!(model)

# ==========================================
# 11. AFFICHAGE DES RÉSULTATS
# ==========================================
status = termination_status(model)

if primal_status(model) == MOI.FEASIBLE_POINT
    MAD_opt = objective_value(model)

    println("\n" * "="^54)
    println(status == MOI.OPTIMAL ? "  SOLUTION OPTIMALE TROUVÉE" :
                                    "  SOLUTION TROUVÉE (LIMITE DE TEMPS ATTEINTE)")
    println("="^54)

    amelioration = MAD_naive > 1e-6 ? ((MAD_naive - MAD_opt) / MAD_naive) * 100 : 0.0
    println("MAD naïf     : $(round(MAD_naive, digits=2))")
    println("MAD Optimisé : $(round(MAD_opt,   digits=2))")
    println("Amélioration : $(round(amelioration, digits=1)) %")

    n = min(O_len, 20)
    println("\n--- COMPARAISON DES CHARGES ($n bacs) ---")
    println("Bac\t| Naïf\t\t| Optimisé\t| Écart L*")
    println("-"^55)
    for k in 1:n
        println("$k\t| $(round(L_naive[k], digits=1))\t"*
                "| $(round(value(L[k]), digits=1))\t"*
                "| $(round(value(z[k]), digits=1))")
    end
    O_len > 20 && println("...\t| ...\t\t| ...\t\t| ...")

    aff = [(r, j, v[r][j], k, bac_p1(k), bac_p2(k))
           for r in R for j in M[r] for k in 1:K_max
           if value(x[r, j, k]) > 0.5]

    println("\n=== CONTENU DES BACS — PASSE 2 (FINAL) ===")
    for b in 1:O_len
        items  = filter(a -> a[6] == b, aff)
        charge = sum(a[3] for a in items; init=0.0)
        ecart  = round(charge - L_star, digits=1)
        println("Bac $b | charge=$(round(charge,digits=1)) | L*=$(round(L_star,digits=1)) | écart=$ecart")
    end

else
    println("\nAucune solution faisable trouvée. Statut : $status")
    println("MAD naïf (référence) : $(round(MAD_naive, digits=2))")
end
