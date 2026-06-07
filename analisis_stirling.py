#!/usr/bin/env python3
# Basado en el ciclo Stirling del libro "Maquinas termicas motoras" (sec 2.3.9)
# + modelo numerico (sec 2.4): V del mecanismo, P·V = m·R·T, integracion paso a paso

import numpy as np
import matplotlib.pyplot as plt
import csv
from datetime import datetime
import os

BASE = os.path.dirname(os.path.abspath(__file__))
RUTA_CSV = os.path.join(BASE, "datos-Stirling-limpio.csv")
RUTA_PNG = os.path.join(BASE, "grafico_PV.png")
RUTA_PROP = os.path.join(BASE, "propiedades_termo.csv")

R = 287.0
P_atm = 101325.0

# ============================================================
# 1. GEOMETRIA (según libro sec 2.4, ec 2.143-2.144)
# ============================================================
D = 0.07              # diametro cilindro [m]
S = 0.03              # carrera piston [m]
r = S / 2.0           # radio manivela [m]
l = 0.05              # longitud biela [m]
A_p = np.pi * D**2 / 4.0
V_sw = A_p * S
V_dead = 7.5e-6
V_total = V_sw + V_dead

H_d = 0.15            # carrera desplazador [m]
V_desp = A_p * H_d
k = V_desp / V_sw
alpha = np.pi / 2     # angulo de fase Gamma

def V_cilindro(theta):
    """Volumen instantaneo segun ec 2.143-2.144 del libro"""
    y = r * np.cos(theta) + np.sqrt(l**2 - (r * np.sin(theta))**2)
    carrera = y - (l - r)
    return A_p * carrera + V_dead

# ============================================================
# 2. LECTURA DE DATOS
# ============================================================
def leer_csv(ruta):
    datos = []
    with open(ruta, 'r', encoding='utf-8') as f:
        reader = csv.reader(f)
        header = next(reader)
        for row in reader:
            if len(row) < 7:
                continue
            try:
                sec = int(row[0])
                time_str = row[1]
                time_frac = float(row[2]) if row[2] else 0
                p_man = float(row[3])
                p_abs = float(row[4])
                t_l = float(row[5])
                t_h = float(row[6])
                freq = float(row[7]) if len(row) > 7 and row[7] else 0
            except (ValueError, IndexError):
                continue
            seg = 0
            if time_str:
                try:
                    dt = datetime.strptime(time_str, "%H:%M:%S")
                    seg = dt.hour*3600 + dt.minute*60 + dt.second + time_frac/100.0
                except:
                    seg = 0
            datos.append([sec, seg, p_abs, t_l, t_h, freq])
    return np.array(datos)

datos = leer_csv(RUTA_CSV)
print(f"Filas leidas: {len(datos)}")

idx_run = datos[:, 5] > 0
datos_run = datos[idx_run]
N = len(datos_run)
print(f"Muestras con motor girando (f>0): {N}")

P = datos_run[:, 2].copy()
TL = datos_run[:, 3].copy()
TH = datos_run[:, 4].copy()
f_vec = datos_run[:, 5].copy()

p_mean = np.mean(P)
T_H_avg = np.mean(TH)
T_L_avg = np.mean(TL)
f_vals = f_vec[f_vec > 0]
f_mean = np.mean(f_vals) if len(f_vals) > 0 else 0

print(f"\nT_H media: {T_H_avg:.1f} K ({T_H_avg-273.15:.1f} C)")
print(f"T_L media: {T_L_avg:.1f} K ({T_L_avg-273.15:.1f} C)")
print(f"p_mean:    {p_mean:.0f} Pa")
print(f"f_mean:    {f_mean:.2f} Hz ({f_mean*60:.0f} RPM)")

# ============================================================
# 3. MASA DE GAS (calibrada a p_mean y geometria)
# ============================================================
phi_m = np.linspace(0, 2*np.pi, 361)
V_m = np.array([V_cilindro(p) for p in phi_m])
T_m = np.where(np.cos(phi_m) > 0, T_L_avg, T_H_avg)
m = p_mean / (R * np.mean(T_m / V_m))

print(f"\nMasa de gas (m):            {m*1000:.4f} g")

# ============================================================
# 4. CICLO IDEAL STIRLING (libro sec 2.3.9, ec 2.134-2.142)
# ============================================================
V_min = V_dead
V_max = V_total

# Estados del ciclo de 4 procesos:
# 1->2: Compresion isotermica a T_L (V_max -> V_min)
# 2->3: Calentamiento isocoro a V_min (T_L -> T_H)
# 3->4: Expansion isotermica a T_H (V_min -> V_max)
# 4->1: Enfriamiento isocoro a V_max (T_H -> T_L)

P1 = m * R * T_L_avg / V_max
P2 = m * R * T_L_avg / V_min
P3 = m * R * T_H_avg / V_min
P4 = m * R * T_H_avg / V_max

print(f"\n--- Ciclo Ideal Stirling 4 procesos (sec 2.3.9) ---")
print(f"Masa de gas (m):           {m*1000:.4f} g")
print(f"P1 (T_L, V_max):           {P1:.0f} Pa")
print(f"P2 (T_L, V_min):           {P2:.0f} Pa")
print(f"P3 (T_H, V_min):           {P3:.0f} Pa")
print(f"P4 (T_H, V_max):           {P4:.0f} Pa")

# Trayectorias del ciclo ideal
Np = 50
V_12 = np.linspace(V_max, V_min, Np)
P_12 = m * R * T_L_avg / V_12

V_23 = np.full(Np, V_min)
P_23 = np.linspace(P2, P3, Np)

V_34 = np.linspace(V_min, V_max, Np)
P_34 = m * R * T_H_avg / V_34

V_41 = np.full(Np, V_max)
P_41 = np.linspace(P4, P1, Np)

V_ideal = np.concatenate([V_12, V_23, V_34, V_41])
P_ideal = np.concatenate([P_12, P_23, P_34, P_41])

# Trabajo del ciclo ideal
W_ideal = 0
for i in range(len(V_ideal)-1):
    W_ideal += 0.5 * (P_ideal[i+1] + P_ideal[i]) * (V_ideal[i+1] - V_ideal[i])

P_ideal_ciclo = W_ideal * f_mean if f_mean > 0 else 0

# Trabajo analitico: W = m*R*(T_H-T_L)*ln(V_max/V_min)
W_ideal_analitico = m * R * (T_H_avg - T_L_avg) * np.log(V_max / V_min)
P_ideal_analitico = W_ideal_analitico * f_mean if f_mean > 0 else 0

print(f"Trabajo/ciclo ideal:        {W_ideal*1000:.2f} mJ (numerico)")
print(f"Trabajo/ciclo ideal:        {W_ideal_analitico*1000:.2f} mJ (analitico)")
print(f"Potencia ideal:             {P_ideal_analitico*1000:.2f} mW")

# Presion media teorica (ec 2.142 del libro)
# p_media_teorica = W / (V_max - V_min) = W / V_sw
p_media_teorica = W_ideal_analitico / V_sw
print(f"Presion media teorica:      {p_media_teorica:.0f} Pa")

eta_Carnot = 1 - T_L_avg / T_H_avg
print(f"Eficiencia de Carnot:       {eta_Carnot*100:.2f} %")

# ============================================================
# 4. MODELO NUMERICO CONTINUO (libro sec 2.4)
#    V(theta) de la geometria, T(theta) del desplazador Gamma
# ============================================================
print(f"\n--- Modelo numerico continuo (sec 2.4) ---")

theta = np.linspace(0, 2*np.pi, 361)
V_cont = np.array([V_cilindro(t) for t in theta])

T_cont = np.where(np.cos(theta) > 0, T_L_avg, T_H_avg)
P_cont = m * R * T_cont / V_cont

delta_P_cont = np.max(P_cont) - np.min(P_cont)
print(f"Masa calibrada (m):        {m*1000:.4f} g")
print(f"Variacion P-P modelo:      {delta_P_cont:.0f} Pa ({delta_P_cont/p_mean*100:.1f}% de p_mean)")

W_cont = 0
for i in range(len(theta)-1):
    W_cont += 0.5 * (P_cont[i+1] + P_cont[i]) * (V_cont[i+1] - V_cont[i])

P_cont_pot = W_cont * f_mean if f_mean > 0 else 0
print(f"Trabajo/ciclo continuo:    {W_cont*1000:.2f} mJ")
print(f"Potencia continua:         {P_cont_pot*1000:.2f} mW")

# ============================================================
# 5. DATOS REALES
#    Se asigna T segun direccion de presion
#    Luego V se obtiene de la geometria usando el angulo estimado
#    que minimiza |P_modelo - P_real| en la rama correspondiente
# ============================================================
print(f"\n--- Datos Reales ---")

T_asignada = np.zeros(N)
T_asignada[0] = TL[0]
for i in range(1, N):
    if P[i] > P[i-1]:
        T_asignada[i] = TH[i]
    else:
        T_asignada[i] = TL[i]

def estimar_theta_real(p_med, t_asig):
    P_rama = m * R * t_asig / V_cont
    idx = np.argmin(np.abs(P_rama - p_med))
    return theta[idx]

thetas_est = np.zeros(N)
V_est = np.zeros(N)
for i in range(N):
    th = estimar_theta_real(P[i], T_asignada[i])
    thetas_est[i] = th
    V_est[i] = V_cilindro(th)

# Ordenar por theta (ciclo completo) y cerrar el lazo
idx_sort = np.argsort(thetas_est)
V_real_ord = V_est[idx_sort]
P_real_ord = P[idx_sort]
V_real_loop = np.concatenate([V_real_ord, [V_real_ord[0]]])
P_real_loop = np.concatenate([P_real_ord, [P_real_ord[0]]])

V_min_est = np.min(V_est)
V_max_est = np.max(V_est)
print(f"V_min estimado:             {V_min_est*1e6:.2f} cm3")
print(f"V_max estimado:             {V_max_est*1e6:.2f} cm3")
print(f"Rango esperado:             [{V_dead*1e6:.2f} - {V_total*1e6:.2f}] cm3")
print(f"(Variacion de P real ±0.5% insuficiente para barrer todo el cilindro)")

# Beale
B_n = 0.015
P_Beale = B_n * p_mean * V_sw * f_mean
print(f"Potencia Beale (B_n=0.015): {P_Beale*1000:.2f} mW")

# Puntos reales en orden de theta para el lazo
W_real = None
Pot_real = None
B_n = 0.015
P_Beale = B_n * p_mean * V_sw * f_mean

print(f"Potencia Beale (B_n=0.015):  {P_Beale*1000:.2f} mW")

# ============================================================
# 6. GRAFICOS
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

ax1.plot(V_ideal*1e6, P_ideal/1000, 'b-', linewidth=2, label='Ideal 4 proc. (sec 2.3.9)')
ax1.plot(V_cont*1e6, P_cont/1000, 'g-', linewidth=1.5, alpha=0.8, label='Modelo continuo (sec 2.4)')
ax1.scatter(V_est*1e6, P/1000, c='tab:red', s=8, alpha=0.5, label=f'Datos reales ({N} pts)')

info = (f"$T_H$ = {T_H_avg:.0f} K\n$T_L$ = {T_L_avg:.0f} K\n"
        f"f = {f_mean:.1f} Hz ({f_mean*60:.0f} RPM)\n"
        f"m = {m*1000:.3f} g\n"
        f"$\\eta_{{Carnot}}$ = {eta_Carnot*100:.1f}%\n"
        f"$P_{{ideal}}$ = {P_ideal_analitico*1000:.0f} mW\n"
        f"$P_{{continua}}$ = {P_cont_pot*1000:.0f} mW\n"
        f"$P_{{Beale}}$ = {P_Beale*1000:.0f} mW")
ax1.text(0.97, 0.97, info, transform=ax1.transAxes, va='top', ha='right',
         bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5), fontsize=8)
ax1.set_xlabel('Volumen (cm$^3$)')
ax1.set_ylabel('Presion Absoluta (kPa)')
ax1.set_title('Diagrama P-V - Motor Stirling Gamma')
ax1.legend(fontsize=7)
ax1.grid(alpha=0.3)

# P-V solo real con ramas coloreadas
dP = np.diff(P)
idx_rise = np.concatenate(([False], dP > 0))
idx_fall = np.concatenate(([False], dP <= 0))
ax2.scatter(V_est[idx_rise]*1e6, P[idx_rise]/1000, c='tab:red', s=20, label='Subida (T=TH)', zorder=3)
ax2.scatter(V_est[idx_fall]*1e6, P[idx_fall]/1000, c='tab:blue', s=20, label='Bajada (T=TL)', zorder=3)
ax2.axvline(x=V_dead*1e6, color='gray', linestyle=':', alpha=0.5, label=f'V_muerto={V_dead*1e6:.1f} cm3')
ax2.axvline(x=V_total*1e6, color='gray', linestyle='--', alpha=0.5, label=f'V_max={V_total*1e6:.1f} cm3')
ax2.set_xlabel('Volumen (cm$^3$)')
ax2.set_ylabel('Presion Absoluta (kPa)')
ax2.set_title('P-V Real: ramas expansion (rojo) y compresion (azul)')
ax2.legend(fontsize=7)
ax2.grid(alpha=0.3)

# Evolucion temporal
t_seg = datos_run[:, 1] - datos_run[0, 1]
ax3.plot(t_seg, P/1000, 'o-', markersize=3, linewidth=0.8, color='tab:green')
ax3.set_xlabel('Tiempo (s)')
ax3.set_ylabel('Presion Absoluta (kPa)')
ax3.set_title('Evolucion temporal de la presion')
ax3.grid(alpha=0.3)

# Temperatura asignada
colors = ['tab:red' if r else 'tab:blue' for r in idx_rise]
ax4.scatter(t_seg, T_asignada, c=colors, s=15, label='T asignada')
ax4.plot(t_seg, TH, '--', color='orange', alpha=0.4, label='TH sensor')
ax4.plot(t_seg, TL, '--', color='cyan', alpha=0.4, label='TL sensor')
ax4.set_xlabel('Tiempo (s)')
ax4.set_ylabel('Temperatura (K)')
ax4.set_title('Temperatura asignada: rojo=TH (subida), azul=TL (bajada)')
ax4.legend(fontsize=7)
ax4.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(RUTA_PNG, dpi=200)
print(f"\nGrafico guardado en: {RUTA_PNG}")

# ============================================================
# 7. EXPORTAR PROPIEDADES
# ============================================================
with open(RUTA_PROP, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['Propiedad', 'Valor', 'Unidad', 'Fuente'])
    w.writerow(['T_H media', f'{T_H_avg:.1f}', 'K', 'datos'])
    w.writerow(['T_L media', f'{T_L_avg:.1f}', 'K', 'datos'])
    w.writerow(['p_mean', f'{p_mean:.0f}', 'Pa', 'datos'])
    w.writerow(['f_mean', f'{f_mean:.2f}', 'Hz', 'datos'])
    w.writerow(['Masa de gas (m)', f'{m*1000:.4f}', 'g', 'pV=mRT'])
    w.writerow(['V_sw', f'{V_sw*1e6:.2f}', 'cm3', 'geometria'])
    w.writerow(['V_dead', f'{V_dead*1e6:.2f}', 'cm3', 'geometria'])
    w.writerow(['V_desp', f'{V_desp*1e6:.2f}', 'cm3', 'geometria'])
    w.writerow(['epsilon (r_cmp)', f'{V_total/V_dead:.3f}', '', 'geometria'])
    w.writerow(['P1 (T_L, V_max)', f'{P1:.0f}', 'Pa', 'ciclo ideal'])
    w.writerow(['P2 (T_L, V_min)', f'{P2:.0f}', 'Pa', 'ciclo ideal'])
    w.writerow(['P3 (T_H, V_min)', f'{P3:.0f}', 'Pa', 'ciclo ideal'])
    w.writerow(['P4 (T_H, V_max)', f'{P4:.0f}', 'Pa', 'ciclo ideal'])
    w.writerow(['W_ideal/ciclo', f'{W_ideal_analitico*1000:.4f}', 'mJ', 'sec 2.3.9'])
    w.writerow(['P_ideal', f'{P_ideal_analitico*1000:.4f}', 'mW', 'sec 2.3.9'])
    w.writerow(['W_continuo/ciclo', f'{W_cont*1000:.4f}', 'mJ', 'sec 2.4'])
    w.writerow(['P_continua', f'{P_cont_pot*1000:.4f}', 'mW', 'sec 2.4'])
    w.writerow(['W_real/ciclo', 'N/A (P resolucion insuficiente)', 'mJ', 'datos'])
    w.writerow(['P_real', 'N/A (P resolucion insuficiente)', 'mW', 'datos'])
    w.writerow(['P_Beale (B_n=0.015)', f'{P_Beale*1000:.4f}', 'mW', 'Beale'])
    w.writerow(['P_media_teorica', f'{p_media_teorica:.0f}', 'Pa', 'ec 2.142'])
    w.writerow(['Eta_Carnot', f'{eta_Carnot*100:.2f}', '%', 'termodinamica'])
    w.writerow(['Variacion P-P real', f'{np.ptp(P):.0f}', 'Pa', 'datos'])
    w.writerow(['V_min estimado', f'{V_min_est*1e6:.2f}', 'cm3', 'datos'])
    w.writerow(['V_max estimado', f'{V_max_est*1e6:.2f}', 'cm3', 'datos'])

print(f"Propiedades exportadas a: {RUTA_PROP}")
print("\n--- ANALISIS COMPLETO ---")
