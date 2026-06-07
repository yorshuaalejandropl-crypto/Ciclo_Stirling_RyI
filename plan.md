# PLAN DE TRABAJO: Diagrama P-V y Propiedades Termodinámicas — Motor Stirling Gamma

## Objetivo
Generar gráfico P-V (ciclo real + ideal), obtener propiedades termodinámicas y recomendar software de graficación compatible.

---

## FASE 1: Entendimiento y Preparación de Datos

### 1.1 Estructura del CSV (`datos-Stirling-limpio.csv`)
El archivo tiene estas columnas reales (8 columnas, no 7 como dice el header):

| Col | Nombre real | Descripción | Ejemplo |
|-----|-------------|-------------|---------|
| 1 | secuencia | Nº de muestra | 2 |
| 2 | TIME_s | Segundos del timestamp | 17:56:31 |
| 3 | TIME_frac | Fracción de segundos (artefacto de conversión) | 48 |
| 4 | P_man (Pa) | Presión manométrica (Pa) | 60 |
| 5 | P_abs (Pa) | Presión absoluta = P_man + P_atm (~101325 Pa) | 101385 |
| 6 | T_L (K) | Temp. foco frío (K) | 403.15 |
| 7 | T_H (K) | Temp. foco caliente (K) | 660.4 |
| 8 | f (Hz) | Frecuencia de giro (RPM/60) | 6 |

**Verificación:** P_abs - P_man ≈ 101325 Pa (presión atmosférica) ✓

### 1.2 Segmentación de datos
- Filtrar datos con `f > 0` (motor girando, ~filas 8-85)
- Segmento más estable: `f = 6 Hz` sostenido (~filas 20-65)
- Las filas con `f = 0` son enfriamiento estacionario (no sirven para P-V)

### 1.3 Cálculo de Volumen Instantáneo (V_inst)
**Problema:** No tenemos el ángulo del cigüeñal (ϕ) en los datos.

**Solución:** Calcular ϕ a partir de la frecuencia y el tiempo entre muestras consecutivas:
```
Δt = diferencia de tiempo entre muestras (s)
Δϕ = 2π · f · Δt   (radianes)
ϕ_i = ϕ_{i-1} + Δϕ
```

**Geometría del motor (del contexto):**
| Parámetro | Valor |
|-----------|-------|
| D (diámetro) | 0.07 m |
| S (carrera) | 0.03 m |
| r = S/2 | 0.015 m |
| l (biela) | 0.05 m |
| A_p = π·D²/4 | 0.003848 m² |
| V_sw = A_p·S | 1.1544e-4 m³ (115.44 cm³) |
| V_dead | ~7.5e-6 m³ (estimado 7.5 cm³) |

**Posición del pistón:**
```
y(ϕ) = r·cos(ϕ) + √(l² − (r·sin(ϕ))²)
V_inst(ϕ) = A_p · y(ϕ) + V_dead
```

---

## FASE 2: Ciclo Ideal — Modelo de Schmidt

### 2.1 Parámetros adimensionales
- `τ = T_H / T_L` (relación de temperaturas)
- `k = V_desplazador / V_piston` (relación de volúmenes)
- `χ = V_dead / V_desplazador` (relación vol. muerto)
- `α = 90° = π/2` (ángulo de fase)

### 2.2 Parámetro de Schmidt
```
δ = √(τ² + k² + 2·τ·k·cos(α)) / (τ + k + 2χ)
```

### 2.3 P-V Ideal (Schmidt)
Generar P(ϕ) y V(ϕ) para ϕ = 0 a 2π usando las ecuaciones de Schmidt para motor Gamma.

### 2.4 Potencia Indicada (Schmidt)
```
P_i = [p_mean · V_sw · f · (τ − 1) · δ · sin(θ)] / [1 + √(1 − δ²)]
```

---

## FASE 3: Ciclo Real — Diagrama P-V Experimental

### 3.1 Construcción
- Calcular V_inst para cada punto con f > 0
- Graficar P_abs vs V_inst
- Identificar el lazo cerrado del ciclo Stirling real

### 3.2 Trabajo Neto Real (Regla del Trapecio)
```
W_neto = Σ [(P_i + P_{i+1}) / 2] · (V_{i+1} − V_i)
```

### 3.3 Potencia Real
```
Pot_real(W) = W_neto (J) · f (Hz)
```

---

## FASE 4: Propiedades Termodinámicas

| Propiedad | Fórmula | Unidad |
|-----------|---------|--------|
| Masa de aire (m) | m = (P_atm · V_total) / (R · T_amb) | kg |
| Eficiencia de Carnot | η_C = 1 − T_L/T_H | % |
| Número de Beale | W_Beale = 0.015 · p_mean · V_sw · f | W |
| Eficiencia real | η_real = W_neto / Q_entrada | % |
| Trabajo neto específico | w_neto = R · (T_H − T_L) · ln(ε) | J/kg |

---

## FASE 5: Software de Graficación — Investigación TermoGraf

### ¿Qué es TermoGraf?
- Software educativo de **Universidad de Zaragoza** (España)
- **NO es código abierto** — es propietario, pero **gratuito para estudiantes** (licencia free para uso no profesional)
- Requiere **Java 1.5+**
- Corre en Windows, Linux y Mac
- Formatos de archivo: `.TPC`, `.TME`, `.EVA` (propietarios binarios)

### ¿Sirve para nuestro caso?
| Aspecto | ¿Compatible? |
|---------|-------------|
| Diagramas P-V interactivos | ✅ Sí, dibujando estados y procesos |
| Aire como gas ideal | ✅ Sí, incluido |
| Cálculo de ciclos termodinámicos | ✅ Sí, ideal para Stirling |
| **Importar datos experimentales CSV** | ❌ **No**, su fuerte es dibujar ciclos manualmente, no importar series de tiempo |
| Generar archivo .TPC desde Python | ❌ **No**, formato binario propietario (Java serialization), no documentado |

### Conclusión sobre TermoGraf
TermoGraf es excelente como **herramienta didáctica** (dibujar el ciclo Stirling ideal manualmente y ver propiedades), pero **no permite importar datos experimentales** para graficar P-V real. No podemos generar archivos .TPC desde Python porque el formato es cerrado.

### Decisión final: Python + matplotlib + numpy

**Motivo:** Es la herramienta más completa y flexible. En un solo script:
- Lee y procesa el CSV
- Calcula volúmenes instantáneos desde la geometría
- Implementa el modelo de Schmidt (ciclo ideal)
- Grafica P-V real + ideal sobrepuestos
- Calcula todas las propiedades termodinámicas
- Exporta resultados a CSV y gráfico PNG

Todo se entrega como un script .py: el usuario solo ejecuta y obtiene resultados. No requiere conocimientos de programación avanzada para usar los resultados.

---

## FASES DE EJECUCIÓN

```
FASE 1: Preparar script con lectura de CSV y geometría
FASE 2: Implementar Schmidt → P-V ideal
FASE 3: Calcular V_inst real → P-V real
FASE 4: Calcular propiedades termodinámicas
FASE 5: Generar gráfico (P-V ideal + real sobrepuestos)
FASE 6: Investigar y documentar software
```

## Archivos de salida
- `grafico_PV.png` — Gráfico P-V (ideal + real)
- `propiedades_termo.csv` — Propiedades calculadas
- Script en Python (.py o .ipynb)
