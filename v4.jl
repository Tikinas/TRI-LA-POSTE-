using JuMP
using HiGHS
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

    R      = 1:nb_tournees
    M      = Dict{Int, UnitRange{Int}}()
    v      = Dict{Int, Dict{Int, Float64}}()
    L_hist = zeros(Float64, O_len)

    for i in 5:length(lines)
        parts = split(strip(lines[i]), ":")
        if length(parts) >= 2
            r        = parse(Int, strip(parts[1]))
            val_strs = split(parts[2], ",", keepempty=false)

            v_list = Float64[]
            for (k, val_str) in enumerate(val_strs)
                val_clean = strip(val_str)
                if val_clean != ""
                    val = parse(Float64, val_clean)
                    # modulo : gère les tournées multi-cycles
                    # position k -> bac physique ((k-1) % O_len) + 1
                    bac = ((k - 1) % O_len) + 1
                    L_hist[bac] += val
                    if val > 0.0
                        push!(v_list, val)
                    end
                end
            end

            M[r] = 1:length(v_list)
            v[r] = Dict(j => v_list[j] for j in 1:length(v_list))
        end
    end

    return nb_tournees, O_len, capacite, opt_sessions, R, M, v, L_hist
end

# ==========================================
# 2. CHARGEMENT
# ==========================================
nb_tournees, O_len, capacite, opt_sessions, R, M, v, L_hist =
    load_instance("test2.txt")
O_set = 1:O_len

# ==========================================
# 3. PARAMÈTRES DÉRIVÉS
# ==========================================
m_max = maximum(length(M[r]) for r in R)
K_max = O_len * O_len   # capacité physique : O_len cycles × O_len bacs
L_max = O_len

L_star   = sum(v[r][j] for r in R for j in M[r]) / O_len
MAD_hist = sum(abs(L_hist[k] - L_star) for k in O_set) / O_len

println("="^52)
println("  PARAMÈTRES DE L'INSTANCE")
println("="^52)
println("Sorties physiques (Bacs) : $O_len")
println("Tournées à traiter       : $nb_tournees")
println("Capacité d'un bac        : $capacite")
println("Sessions optimales       : $opt_sessions")
println("-"^52)
println("Objets max (m_max)       : $m_max")
println("K_max                    : $K_max  ($O_len cycles × $O_len bacs)")
println("Charge cible (L*)        : $(round(L_star, digits=2))")
println("MAD du Fichier           : $(round(MAD_hist, digits=2))")
println("="^52)

# ==========================================
# 4. FONCTIONS PASSE 1 / PASSE 2
# ==========================================
bac_p1(k) = div(k - 1, O_len) + 1    # numéro de cycle (ligne)
bac_p2(k) = mod(k - 1, O_len) + 1    # sortie physique (colonne)

# ==========================================
# 5. FENÊTRAGE DYNAMIQUE (ratio³ de v2)
#    + BORNES DE PRÉCÉDENCE PAR ITEM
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
    lignes_max = div(K_max, O_len)       # = O_len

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
            k_min   = j                      # précédence : item j >= position j
            k_max_j = K_max - (m_r - j)     # précédence : laisser de la place aux suivants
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
# 6. MODÈLE
# ==========================================
model = Model(HiGHS.Optimizer)
set_silent(model)
set_time_limit_sec(model, 600.0)

@variable(model, x[r in R, j in M[r], k in 1:K_max], Bin)
@variable(model, L[k in O_set] >= 0)
@variable(model, z[k in O_set] >= 0)

P = appliquer_fenetrage!(x, R, M, O_len, K_max, m_max)

# ==========================================
# 7. OBJECTIF
# ==========================================
@objective(model, Min, (1 / O_len) * sum(z[k] for k in O_set))

# ==========================================
# 8. CONTRAINTES
# ==========================================

# (1) Linéarisation MAD
@constraint(model, [k in O_set], L[k] - L_star <=  z[k])
@constraint(model, [k in O_set], L[k] - L_star >= -z[k])

# (2) Affectation unique — seulement sur la fenêtre P[r]
for r in R
    for j in M[r]
        @constraint(model, sum(x[r, j, k] for k in 1:P[r]) == 1)
    end
end

# (3) Une tournée n'utilise pas deux fois la même position — seulement sur P[r]
for r in R
    for k in 1:P[r]
        @constraint(model, sum(x[r, j, k] for j in M[r]) <= 1)
    end
end

# (4) Respect de l'ordre strictement croissant (modèle déroulé, PDF eq.11)
for r in R
    m_r = length(M[r])
    for j in 1:(m_r - 1)
        @constraint(model,
            1 + sum(k * x[r, j, k] for k in 1:P[r]) <=
                sum(k * x[r, j+1, k] for k in 1:P[r])
        )
    end
end

# (5) Charges par cycles — sommation modulo (PDF eq.12)
@constraint(model, [k in O_set],
    sum(v[r][j] * x[r, j, k + O_len * (l - 1)]
        for r in R, j in M[r], l in 1:L_max) == L[k]
)

# ==========================================
# 9. RÉSOLUTION
# ==========================================
println("\n⏳ Résolution en cours...")
optimize!(model)

# ==========================================
# 10. AFFICHAGE DES RÉSULTATS
# ==========================================
status = termination_status(model)

if primal_status(model) == MOI.FEASIBLE_POINT
    MAD_opt = objective_value(model)

    println("\n" * "="^52)
    println(status == MOI.OPTIMAL ? "  SOLUTION OPTIMALE TROUVÉE" :
                                    "  SOLUTION TROUVÉE (LIMITE DE TEMPS ATTEINTE)")
    println("="^52)

    if MAD_hist > 1e-6
        amelioration = ((MAD_hist - MAD_opt) / MAD_hist) * 100
        println("MAD du Fichier : $(round(MAD_hist, digits=2))")
        println("MAD Optimisé   : $(round(MAD_opt,  digits=2))")
        println("Amélioration   : $(round(amelioration, digits=1)) %")
    else
        println("MAD du Fichier : 0.0  (solution de référence déjà parfaite)")
        println("MAD Optimisé   : $(round(MAD_opt, digits=2))")
    end

    # --- Tableau comparatif ---
    n = min(O_len, 20)
    println("\n--- COMPARAISON DES CHARGES ($(n) premiers bacs) ---")
    println("Bac\t| Fichier\t| Optimisé\t| Écart L*")
    println("-"^55)
    for k in 1:n
        println("$k\t| $(round(L_hist[k],    digits=1))\t"*
                "| $(round(value(L[k]),  digits=1))\t"*
                "| $(round(value(z[k]),  digits=1))")
    end
    O_len > 20 && println("...\t| ...\t\t| ...\t\t| ...")

    # --- Affectation complète passe 1 / passe 2 ---
    aff = [(r, j, v[r][j], k, bac_p1(k), bac_p2(k))
           for r in R for j in M[r] for k in 1:K_max
           if value(x[r, j, k]) > 0.5]

    println("\n=== CONTENU DES BACS — PASSE 1 ===")
    for b in 1:O_len
        items  = filter(a -> a[5] == b, aff)
        charge = sum(a[3] for a in items; init=0.0)
        println("Bac P1-$b | charge=$(round(charge, digits=1))")
        for a in sort(items, by=a->a[4])
            println("  T$(a[1]) C$(a[2]) v=$(a[3]) | pos=$(a[4]) → bac final=$(a[6])")
        end
    end

    println("\n=== CONTENU DES BACS — PASSE 2 (FINAL) ===")
    for b in 1:O_len
        items  = filter(a -> a[6] == b, aff)
        charge = sum(a[3] for a in items; init=0.0)
        ecart  = round(charge - L_star, digits=1)
        println("Bac $b | charge=$(round(charge,digits=1)) | L*=$(round(L_star,digits=1)) | écart=$ecart")
    end

else
    println("\nAucune solution faisable trouvée. Statut : $status")
    println("MAD du Fichier (référence) : $(round(MAD_hist, digits=2))")
end
