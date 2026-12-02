using JuMP
using HiGHS
import MathOptInterface as MOI

# ==========================================
# 1. LECTURE INSTANCE
# ==========================================
function load_instance(filepath)
    lines = readlines(filepath)
    filter!(x -> strip(x) != "", lines)

    O_len        = parse(Int, strip(lines[1]))
    nb_tournees = parse(Int, strip(lines[2]))
    capacity    = parse(Int, strip(lines[3]))
    opt_sessions = parse(Int, strip(lines[4]))

    R = 1:nb_tournees
    M = Dict{Int, UnitRange{Int}}()
    v = Dict{Int, Dict{Int, Float64}}()

    for i in 5:length(lines)
        parts = split(strip(lines[i]), ":")

        if length(parts) >= 2
            r = parse(Int, strip(parts[1]))
            volumes = split(parts[2], ",")

            vals = Float64[]

            for x in volumes
                s = strip(x)
                if s != ""
                    val = parse(Float64, s)
                    if val > 0
                        push!(vals, val)
                    end
                end
            end

            M[r] = 1:length(vals)
            v[r] = Dict(j => vals[j] for j in 1:length(vals))
        end
    end

    return nb_tournees, O_len, capacity, opt_sessions, R, M, v
end

# ==========================================
# 2. CHARGEMENT
# ==========================================
nb_tournees, O_len, capacity, opt_sessions, R, M, v = load_instance("test2.txt")

m_max = maximum(length(M[r]) for r in R)
K_max = O_len * O_len
L_star = sum(v[r][j] for r in R for j in M[r]) / O_len

println("=== INSTANCE ===")
println("Sorties physiques : ", O_len)
println("Tournées : ", nb_tournees)
println("Capacité indiquée : ", capacity)
println("Sessions optimales : ", opt_sessions)
println("Total courriers : ", sum(length(M[r]) for r in R))
println("Taille max tournée : ", m_max)
println("Positions virtuelles K_max : ", K_max)
println("Charge idéale L* : ", round(L_star, digits=2))

# ==========================================
# 3. FONCTIONS POSITIONS VIRTUELLES
# ==========================================
function bac_p1(k, O_len)
    return div(k - 1, O_len) + 1
end

function bac_p2(k, O_len)
    return mod(k - 1, O_len) + 1
end

# ==========================================
# 4. CATÉGORISATION PAR TAILLE
# ==========================================
function categorie_tournee(taille, O_len)
    if taille <= O_len
        return "petite"
    elseif taille <= 3 * O_len
        return "moyenne"
    elseif taille <= 6 * O_len
        return "grande"
    else
        return "très grande"
    end
end

# ==========================================
# 5. FENÊTRAGE DYNAMIQUE GÉNÉRALISÉ
# ==========================================
function positions_autorisees(taille, O_len, K_max, m_max)
    lignes_min = ceil(Int, taille / O_len)
    lignes_max = div(K_max, O_len)

    if taille <= O_len
        lignes = 1
    else
        ratio = taille / m_max
        lignes_restantes = lignes_max - lignes_min

        # Plus la tournée est proche de la plus grande tournée,
        # plus elle reçoit de lignes virtuelles.
        bonus = ceil(Int, lignes_restantes * ratio^3)

        lignes = lignes_min + bonus
    end

    lignes = max(lignes, lignes_min)
    lignes = min(lignes, lignes_max)

    return 1:(lignes * O_len)
end

# ==========================================
# 6. MODÈLE
# ==========================================
model = Model(HiGHS.Optimizer)
set_silent(model)
set_time_limit_sec(model, 300.0)

@variable(model, x[r in R, j in M[r], k in 1:K_max], Bin)
@variable(model, L[k in 1:O_len] >= 0)
@variable(model, z[k in 1:O_len] >= 0)

## ==========================================
# 7. FENÊTRAGE
# ==========================================
println("\n=== CATÉGORISATION ET FENÊTRAGE ===")

function appliquer_fenetrage!(x, R, M, O_len, K_max, m_max)
    variables_fixees = 0
    variables_totales = 0

    for r in R
        taille = length(M[r])
        allowed = positions_autorisees(taille, O_len, K_max, m_max)
        lignes = div(last(allowed), O_len)

        println(
            "Tournée ", r,
            " | taille = ", taille,
            " | catégorie = ", categorie_tournee(taille, O_len),
            " | lignes virtuelles = ", lignes,
            " | positions autorisées = 1:", last(allowed)
        )

        for j in M[r]
            for k in 1:K_max
                variables_totales += 1

                if !(k in allowed)
                    fix(x[r, j, k], 0.0; force=true)
                    variables_fixees += 1
                end
            end
        end
    end

    return variables_fixees, variables_totales
end

variables_fixees, variables_totales = appliquer_fenetrage!(
    x, R, M, O_len, K_max, m_max
)

println("\nVariables fixées à 0 : ", variables_fixees, " / ", variables_totales)
println("Variables restantes : ", variables_totales - variables_fixees)
# ==========================================
# 8. OBJECTIF
# ==========================================
@objective(model, Min, (1 / O_len) * sum(z[k] for k in 1:O_len))

# ==========================================
# 9. CONTRAINTES
# ==========================================

# MAD
@constraint(model, [k in 1:O_len], L[k] - L_star <= z[k])
@constraint(model, [k in 1:O_len], L[k] - L_star >= -z[k])

# Chaque courrier affecté une seule fois
@constraint(model, [r in R, j in M[r]],
    sum(x[r, j, k] for k in 1:K_max) == 1
)

# Une tournée ne peut pas utiliser deux fois la même position virtuelle
@constraint(model, [r in R, k in 1:K_max],
    sum(x[r, j, k] for j in M[r]) <= 1
)

# Respect de l'ordre dans chaque tournée
for r in R
    if length(M[r]) > 1
        @constraint(model, [j in 1:(length(M[r]) - 1)],
            sum(k * x[r, j, k] for k in 1:K_max)
            <=
            sum(k * x[r, j + 1, k] for k in 1:K_max)
        )
    end
end

# Charge finale des bacs physiques
@constraint(model, [k_phys in 1:O_len],
    sum(
        v[r][j] * x[r, j, k_virtual]
        for r in R, j in M[r], k_virtual in 1:K_max
        if bac_p2(k_virtual, O_len) == k_phys
    ) == L[k_phys]
)

# Si capacity est une limite stricte, décommente :
# @constraint(model, [k in 1:O_len], L[k] <= capacity)

# ==========================================
# 10. RÉSOLUTION
# ==========================================
optimize!(model)

# ==========================================
# 11. AFFICHAGE
# ==========================================
println("\n=== RÉSULTAT ===")
println("Statut : ", termination_status(model))

if primal_status(model) == MOI.FEASIBLE_POINT

    println("MAD : ", round(objective_value(model), digits=2))
    println("Charge idéale L* : ", round(L_star, digits=2))

    aff = []

    for r in R
        for j in M[r]
            for k in 1:K_max
                if value(x[r, j, k]) > 0.5
                    push!(aff, (
                        r,
                        j,
                        v[r][j],
                        k,
                        bac_p1(k, O_len),
                        bac_p2(k, O_len)
                    ))
                end
            end
        end
    end

    # ======================================
    # PASSE 1
    # ======================================
    println("\n=== CONTENU DES BACS APRÈS PASSE 1 ===")

    for b in 1:O_len
        contenu = [a for a in aff if a[5] == b]
        charge = sum((a[3] for a in contenu); init=0.0)

        println("\nBac passe 1 ", b, " | charge = ", round(charge, digits=2))

        if isempty(contenu)
            println("  vide")
        else
            for a in sort(contenu, by = x -> x[4])
                println(
                    "  T", a[1],
                    " C", a[2],
                    " V=", a[3],
                    " | pos virtuelle=", a[4],
                    " | futur bac réel=", a[6]
                )
            end
        end
    end

    # ======================================
    # PASSE 2
    # ======================================
    println("\n=== CONTENU DES BACS APRÈS PASSE 2 ===")

    for b in 1:O_len
        contenu = [a for a in aff if a[6] == b]
        charge = sum((a[3] for a in contenu); init=0.0)
        ecart = charge - L_star

        println(
            "\nBac réel final ", b,
            " | charge = ", round(charge, digits=2),
            " | L* = ", round(L_star, digits=2),
            " | écart = ", round(ecart, digits=2)
        )

        if isempty(contenu)
            println("  vide")
        else
            for a in sort(contenu, by = x -> x[4])
                println(
                    "  T", a[1],
                    " C", a[2],
                    " V=", a[3],
                    " | pos virtuelle=", a[4],
                    " | vient ligne virtuelle=", a[5]
                )
            end
        end
    end

    # ======================================
    # RÉSUMÉ FINAL
    # ======================================
    println("\n=== RÉSUMÉ DES CHARGES FINALES ===")

    for k in 1:O_len
        println(
            "Bac ", k,
            " | charge = ", round(value(L[k]), digits=2),
            " | idéal = ", round(L_star, digits=2),
            " | écart = ", round(value(L[k]) - L_star, digits=2)
        )
    end

else
    println("Aucune solution faisable trouvée.")
end