# CONTEXTO PARA CLAUDE — Análisis de Motor Stirling Gamma

Este documento organiza el contexto técnico, fórmulas, teoría y procedimientos para el análisis termodinámico de un **motor Stirling tipo Gamma** construido con latas recicladas. Es material de apoyo para tesis de ingeniería mecánica.

---

## ÍNDICE

1. [Geometría del Motor (cotas del plano)](#1-geometria-del-motor)
2. [Ecuación de Estado — Gases](#2-ecuacion-de-estado)
3. [Bloque Ideal — Modelo de Schmidt](#3-bloque-ideal-schmidt)
4. [Bloque Real — Datos Experimentales](#4-bloque-real-experimental)
5. [Eficiencia y Validación](#5-eficiencia-y-validacion)
6. [Tabla de Variables](#6-tabla-de-variables)
7. [Glosario de Conceptos Clave](#7-glosario)

---

## 1. GEOMETRÍA DEL MOTOR

### 1.1 Dimensiones del Plano

| Parámetro | Símbolo | Valor | Unidad |
|-----------|---------|-------|--------|
| Diámetro del cilindro (potencia y desplazador) | D | 0.07 | m (70 mm) |
| Altura cámara del desplazador | H_d | 0.15 | m (150 mm) |
| Altura cámara del pistón de trabajo | H_p | 0.06 | m (60 mm) |
| Carrera del pistón | S | 0.03 | m (3 cm) |
| Radio de la manivela | r = S/2 | 0.015 | m (1.5 cm) |
| Longitud de la biela | l | ~0.05 | m (5 cm, estimado) |
| Conducto de interconexión (diámetro) | D_t | 0.01 | m (10 mm) |
| Conducto de interconexión (longitud) | L_t | 0.02 | m (20 mm) |
| Excentricidad | e | 0 | m (asumida cero) |

### 1.2 Área del Pistón de Potencia (A_p)

**Fórmula:**
```
A_p = (π · D²) / 4
```

**Variables:**
- `D`: Diámetro interno del cilindro de potencia (m)
- `π`: 3.14159...

**Cálculo con datos del plano:**
```
A_p = (3.1416 · 0.07²) / 4 = 0.003848 m² = 38.48 cm²
```

**Teoría:** Es la superficie donde la presión del gas empuja. A mayor área, más fuerza total para una misma presión.

### 1.3 Volumen Desplazado o Cilindrada (V_sw)

**Fórmula:**
```
V_sw = A_p · S
```

**Variables:**
- `S`: Carrera (Stroke) — distancia que recorre el pistón de PMI a PMS (m)

**Cálculo con datos del plano:**
```
V_sw = 0.003848 m² · 0.03 m = 0.00011544 m³ = 115.44 cm³
```

**Teoría:** Es la capacidad pulmonar del motor. Si el pistón no se mueve, no hay cambio de volumen, y sin cambio de volumen no hay trabajo mecánico (W = ∫P dV).

**Metáfora:** La cilindrada es como el tamaño de una jeringa; cuanto más la jales, más aire puedes mover.

### 1.4 Volumen Muerto (V_dead)

Es el aire "perezoso" — el espacio que el pistón nunca llega a tocar: conductos, espacios en el regenerador, esquinas.

**Valores del plano:**
- Conducto: V = (π · 0.01² / 4) · 0.02 = 1.57 cm³
- Espacio residual en cámara del pistón: ~2-5 cm³ (estimado)
- **Total estimado V_dead ≈ 5-10 cm³**

**Cómo medirlo:** Llenar los espacios con agua usando una jeringa (con el motor apagado).

**Metáfora:** La cilindrada son tus pulmones; el volumen muerto es el aire en tu garganta — está ahí, ocupa espacio, pero no ayuda a respirar.

### 1.5 Relación de Compresión (ε o r_cmp)

**Fórmula:**
```
ε = V_max / V_min = (V_sw + V_dead) / V_dead
```

**Variables:**
- `V_max = V_sw + V_dead`: Cilindrada + Volumen Muerto
- `V_min = V_dead`: Solo el Volumen Muerto

**Valor típico en motores de latas:** 1.5 a 2.0

**Teoría:** A mayor relación de compresión, más trabajo por ciclo. Es el parámetro más importante para el rendimiento.

### 1.6 Relación de Volúmenes (k)

**Fórmula:**
```
k = V_desplazador / V_piston
```

**Variables:**
- `V_desplazador`: Volumen barrido por el pistón grande (desplazador)
- `V_piston`: Cilindrada del pistón de potencia (V_sw)

**Valor óptimo en Gamma:** 0.55 a 0.75

**Teoría:** En motores Gamma, el valor óptimo para que el motor no se frene por su propia fricción debe estar entre 0.55 y 0.75. Explica por qué el motor se mueve o por qué le cuesta arrancar.

### 1.7 Posición Instantánea del Pistón (y)

**Fórmula (mecanismo biela-manivela-corredera):**
```
y(ϕ) = r·cos(ϕ) + √(l² − (r·sin(ϕ) − e)²)
```

**Variables:**
- `r`: Radio de la manivela = S/2 (m)
- `l`: Longitud de la biela (m)
- `ϕ`: Ángulo del cigüeñal (de 0° a 360°)
- `e`: Excentricidad (0 si está alineado)

**Teoría:** Es la Cinemática de Mecanismos. Permite saber exactamente dónde está el pistón en cada milisegundo de giro. Vital para dibujar el gráfico P-V real.

**Volumen instantáneo:**
```
V_inst(ϕ) = (A_p · y(ϕ)) + V_dead
```

---

## 2. ECUACIÓN DE ESTADO

### 2.1 Ley de los Gases Ideales

**Fórmula:**
```
P · V = n · R_u · T
```

**Variables:**
- `P`: Presión absoluta (Pa) — Presión del sensor + Presión atmosférica
- `V`: Volumen total instantáneo (m³)
- `n`: Número de moles (en ciclo cerrado, n no cambia)
- `R_u`: Constante universal de los gases = 8.314 J/(mol·K)
- `T`: Temperatura absoluta en Kelvin: T(K) = T(°C) + 273.15

### 2.2 Versión con Masa (recomendada)

**Fórmula:**
```
P · V = m · R · T
```

**Variables:**
- `m`: Masa de aire (kg)
- `R`: Constante específica del aire = 287 J/(kg·K) (0.287 kJ/(kg·K))

**Justificación:** En ingeniería mecánica, trabajar con masa es más intuitivo que con moles. La masa en un motor Stirling (ciclo cerrado) es constante.

### 2.3 Masa de Aire Fija (m)

Se calcula una sola vez con condiciones ambientales de llenado:

**Fórmula:**
```
m = (P_atm · V_total) / (R · T_amb)
```

**Variables:**
- `P_atm`: Presión atmosférica local (Pa) — ≈101,325 Pa
- `V_total = V_sw + V_dead`: Volumen máximo (m³)
- `R`: 287 J/(kg·K)
- `T_amb`: Temperatura ambiente (K)

**Metáfora:** Es como saber exactamente cuánta gente hay en un cuarto cerrado; pueden saltar o correr, pero el número de personas es el mismo.

### 2.4 Justificación de Gas Ideal (Z ≈ 1)

Para el rango de operación del motor (25 °C a 700 °C, presiones atmosféricas), el factor de compresibilidad Z es prácticamente 1.

**Cálculo de prueba con correlaciones de Abbott:**

Para el foco frío (25 °C = 298.15 K):
- T_r = 298.15 / 132.5 = 2.25
- P_r = 200 / 3770 = 0.053
- B_0 = 0.083 − 0.422 / (2.25^1.6) = −0.032
- B_1 = 0.139 − 0.172 / (2.25^4.2) = 0.133
- Z = 1 + B_0·(P_r/T_r) + ω·B_1·(P_r/T_r) = 0.9992 → **Desviación < 0.08%**

Para el foco caliente (700 °C = 973.15 K):
- T_r = 973.15 / 132.5 = 7.34
- Z = 1.0004 → **Desviación despreciable**

**Texto para tesis:** "Se optó por el modelo de Gas Ideal con propiedades variables, ya que el factor de compresibilidad (Z) calculado para las condiciones de operación (25 °C a 700 °C) presenta una desviación menor al 1% respecto a la idealidad, lo que hace que el uso de ecuaciones de estado complejas no aporte una mejora significativa en la precisión del análisis térmico."

### 2.5 Factor de Compresibilidad (Z) — Si se requiere

**Fórmula general:**
```
Z = (P · v) / (R · T)
```
donde `v` es el volumen específico (m³/kg).

**Correlaciones de Abbott:**
```
B_0 = 0.083 − 0.422 / (T_r^1.6)
B_1 = 0.139 − 0.172 / (T_r^4.2)
Z_0 = 1 + B_0 · (P_r / T_r)
Z_1 = B_1 · (P_r / T_r)
Z = Z_0 + ω · Z_1
```

**Propiedades críticas del aire:**
- Temperatura crítica T_c = 132.5 K
- Presión crítica P_c = 3.77 MPa (37.7 bar)
- Factor acéntrico ω = 0.035

---

## 3. BLOQUE IDEAL — MODELO DE SCHMIDT

Este es el modelo de "primer orden", estándar mundial para motores Stirling Gamma. Asume gas ideal y movimiento sinusoidal de los pistones.

### 3.1 Relaciones Adimensionales

**Relación de Temperaturas (τ):**
```
τ = T_H / T_L
```
- `T_H`: Temperatura del foco caliente (K)
- `T_L`: Temperatura del foco frío (K)

Si τ se acerca a 1 (temperaturas iguales), el motor se detiene. Entre menor τ, más potente el ciclo.

**Relación de Volumen Muerto (χ):**
```
χ = V_dead / V_desplazador
```

### 3.2 Parámetro de Schmidt (δ)

**Fórmula:**
```
δ = √(τ² + k² + 2·τ·k·cos(α)) / (τ + k + 2χ)
```

**Variables:**
- `τ`: Relación de temperaturas (T_H/T_L)
- `k`: Relación de volúmenes (V_desplazador/V_piston)
- `χ`: Relación de volumen muerto (V_dead/V_desplazador)
- `α`: Ángulo de fase (90° = π/2 rad)

**Valor típico para motores caseros:** δ ≈ 0.30 a 0.35

### 3.3 Potencia Indicada (P_i)

**Fórmula maestra de Schmidt:**
```
P_i = [p_mean · V_sw · f · (τ − 1) · δ · sin(θ)] / [1 + √(1 − δ²)]
```

**Desglose de variables:**

| Símbolo | Nombre | Descripción | Unidad |
|---------|--------|-------------|--------|
| `p_mean` | Presión promedio | Promedio de presión del ciclo (Arduino) | Pa |
| `V_sw` | Cilindrada | Volumen desplazado por el pistón | m³ |
| `f` | Frecuencia | RPM / 60 | Hz |
| `τ` | Relación de temperaturas | T_H / T_L (Kelvin) | adimensional |
| `δ` | Parámetro de Schmidt | Incluye volumen muerto y temperaturas | adimensional |
| `θ` | Ángulo de fase | Desfase entre desplazador y pistón (≈90°) | rad |

**Teoría para la tesis:** El Análisis de Schmidt asume que el gas es Ideal y que los pistones se mueven como ondas sinusoidales. Es el estándar de oro para motores tipo Gamma de baja potencia porque simplifica las integrales complejas en una sola ecuación algebraica.

**Metáfora:** Es la velocidad máxima que dice el velocímetro de un carro; es lo que "podría" alcanzar en condiciones perfectas.

### 3.4 Trabajo Isotérmico del Ciclo Ideal

**Compresión isotérmica (1→2), trabajo consumido:**
```
w_1→2 = R · T_L · ln(v_1 / v_2)
```

**Expansión isotérmica (3→4), trabajo producido:**
```
w_3→4 = R · T_H · ln(v_3 / v_4)
```

**Trabajo neto específico:**
```
w_neto = w_1→2 + w_3→4 = R · (T_H − T_L) · ln(r_cmp)
```

### 3.5 Calor en Procesos Isocóricos (Regeneración)

**Calentamiento (2→3):**
```
q_2→3 = c_v · (T_H − T_L)
```

**Enfriamiento (4→1):**
```
q_4→1 = c_v · (T_L − T_H)
```

**Valores de calores específicos para el aire:**
- `c_p` = 1.005 kJ/(kg·K) (a 0 °C)
- `c_v` = 0.718 kJ/(kg·K) (a 0 °C)
- **Relación de Mayer:** `R = c_p − c_v` → 0.287 = 1.005 − 0.718 ✓

---

## 4. BLOQUE REAL — DATOS EXPERIMENTALES

### 4.1 Calibración del Sensor MPX5010DP

**Fórmula del fabricante:**
```
V_out = V_s · (0.09 · P + 0.04)
```

**Despejando presión:**
```
P = ((V_out / V_s) − 0.04) / 0.09 + tolP
```

**Variables:**
- `V_out`: Voltaje que lee el Arduino (V)
- `V_s`: Voltaje de alimentación del sensor (5V)
- `tolP`: Factor de ajuste para coincidir con manómetro local

**¡IMPORTANTE!** Esta es presión manométrica. Para termodinámica usar:
```
P_abs = P_sensor + P_atm
```
donde P_atm ≈ 101,325 Pa.

### 4.2 Captura de Datos

| Dato | Sensor | Unidad |
|------|--------|--------|
| T_H (Foco Caliente) | Termocupla/Infrarrojo | K (°C + 273.15) |
| T_L (Foco Frío) | Termocupla/Infrarrojo | K (°C + 273.15) |
| P_inst (Presión instantánea) | MPX5010DP + Arduino | Pa |
| RPM (Velocidad de giro) | Sensor óptico | rpm |
| Masa de aire (m) | Calculada una vez | kg |

### 4.3 Volumen Instantáneo Real

1. Medir ϕ con sensor de RPM (0° a 360°)
2. Aplicar fórmula de posición:
```
y(ϕ) = r·cos(ϕ) + √(l² − (r·sin(ϕ))²)   (e=0)
```
3. Calcular volumen:
```
V_inst(ϕ) = A_p · y(ϕ) + V_dead
```

### 4.4 Diagrama P-V y Trabajo Neto

1. En Excel: eje Y = P_abs, eje X = V_inst
2. Se forma un lazo cerrado (el ciclo Stirling real)
3. El área dentro del lazo es el Trabajo Neto por Ciclo (W_neto)

**Regla del Trapecio para integración numérica:**
```
W = Σ [(P_i + P_{i+1}) / 2] · (V_{i+1} − V_i)
```

**Potencia real:**
```
Pot(W) = W_neto (J) · f (Hz)
```

**Metáfora:** El lazo P-V es como el "estómago" del motor. Si es muy delgado, el motor está "desnutrido" (fugas o mucha fricción). Si es gordo, el motor es un atleta fuerte.

### 4.5 Potencia al Eje (con pérdidas mecánicas)

```
W_s = E · P_i
```

**Variables:**
- `E`: Efectividad mecánica (0.7 a 0.9 en motores reales; 0.5 a 0.6 en motores de latas)

**Metáfora:** P_i es el sueldo bruto; W_s es lo que realmente llega al bolsillo después de que el banco (fricción) cobra sus comisiones.

---

## 5. EFICIENCIA Y VALIDACIÓN

### 5.1 Eficiencia de Carnot (límite máximo)

```
η_C = 1 − (T_L / T_H)
```

**Variables:**
- `T_L`: Temperatura del foco frío (K)
- `T_H`: Temperatura del foco caliente (K)

**Ejemplo con datos:** T_H = 700 °C = 973.15 K, T_L = 25 °C = 298.15 K
```
η_C = 1 − (298.15 / 973.15) = 0.6936 = 69.36%
```

**Teoría:** Es el límite máximo impuesto por la Segunda Ley de la Termodinámica. Ningún motor en el universo puede superar este número.

**Metáfora:** Es como la "nota máxima" de un examen (un 10). Tu motor sacará un 1 o un 2 debido a pérdidas, pero siempre debes compararlo con ese 10.

### 5.2 Eficiencia Real

```
η_real = W_neto / Q_entrada
```

**Variables:**
- `W_neto`: Trabajo del lazo P-V (J)
- `Q_entrada`: Calor suministrado por el mechero (J)

**Valor esperado en motores de latas:** 2% a 10%

### 5.3 Número de Beale (validación empírica)

```
W_Beale = B_n · p_mean · V_sw · f
```

**Variables:**
- `B_n`: Número de Beale = 0.015 (para motores Stirling a ~900 K)
- `p_mean`: Presión promedio del ciclo (Pa)
- `V_sw`: Cilindrada (m³)
- `f`: Frecuencia (Hz)

**Interpretación:** Si la potencia real se acerca al valor de Beale, el motor está bien diseñado según estándares de ingeniería. Si tu Schmidt da 7 W y Beale da 5 W, hay coherencia científica.

### 5.4 Pérdidas a considerar en la tesis

| Tipo | Causa | Cómo mitigarlo |
|------|-------|----------------|
| Pérdidas mecánicas | Fricción biela-manivela, sellos | Lubricación externa |
| Pérdidas térmicas | Calor escapando por paredes de la lata | Aislamiento térmico |
| Volumen muerto | Conductos y espacios no barridos | Minimizar diseño |
| Sincronización | Desfase distinto a 90° | Verificar cigüeñal |

---

## 6. TABLA DE VARIABLES

| Símbolo | Nombre | Unidad | Fórmula/Valor |
|---------|--------|--------|---------------|
| D | Diámetro del cilindro | m | 0.07 |
| S | Carrera del pistón | m | 0.03 |
| r | Radio de manivela | m | S/2 = 0.015 |
| l | Longitud de biela | m | ~0.05 |
| A_p | Área del pistón | m² | π·D²/4 |
| V_sw | Cilindrada | m³ | A_p · S |
| V_dead | Volumen muerto | m³ | Medición directa |
| V_max | Volumen máximo | m³ | V_sw + V_dead |
| ε | Relación de compresión | — | V_max / V_dead |
| k | Relación de volúmenes | — | V_desplazador / V_piston |
| T_H | Temp. foco caliente | K | °C + 273.15 |
| T_L | Temp. foco frío | K | °C + 273.15 |
| τ | Relación de temperaturas | — | T_H / T_L |
| χ | Relación vol. muerto | — | V_dead / V_desplazador |
| δ | Parámetro de Schmidt | — | Ecuación (sección 3.2) |
| α | Ángulo de fase | rad | π/2 (90°) |
| p_mean | Presión promedio | Pa | Lectura Arduino |
| f | Frecuencia | Hz | RPM / 60 |
| P_i | Potencia indicada | W | Fórmula Schmidt |
| η_C | Eficiencia Carnot | % | 1 − T_L/T_H |
| B_n | Número de Beale | — | 0.015 |
| R | Constante del aire | J/(kg·K) | 287 |
| c_p | Calor esp. a P cte. | kJ/(kg·K) | 1.005 |
| c_v | Calor esp. a V cte. | kJ/(kg·K) | 0.718 |
| P_atm | Presión atmosférica | Pa | ~101,325 |
| ω | Factor acéntrico (aire) | — | 0.035 |
| T_c | Temp. crítica (aire) | K | 132.5 |
| P_c | Presión crítica (aire) | MPa | 3.77 |

---

## 7. GLOSARIO

### Excentricidad (e)
Distancia lateral entre el eje del pistón y el centro de rotación del cigüeñal. En el motor analizado, e = 0 (mecanismo centrado). Modifica la simetría del movimiento del pistón.

### Regenerador (lana de acero)
Actúa como esponja térmica: guarda calor cuando el aire va al foco frío y lo devuelve cuando va al caliente. Sin él, se gastaría el triple de combustible.

### Relación de Mayer
```
R = c_p − c_v
```
Permite hallar un calor específico conociendo el otro y la constante R del gas.

### Diagrama P-V
Gráfico de Presión vs. Volumen. El área encerrada es el trabajo neto por ciclo. Es la "huella digital" del motor.

### PMI / PMS
- **PMI**: Punto Muerto Inferior (volumen máximo)
- **PMS**: Punto Muerto Superior (volumen mínimo)

### Factor de Compresibilidad (Z)
Mide la desviación de un gas real respecto al ideal. Z = 1 significa comportamiento ideal. Para el aire a 700 °C y presión atmosférica, Z ≈ 1.

---

## ANEXO: Flujo de Trabajo Recomendado

```
1. MEDIR GEOMETRÍA
   → D, S, l, V_dead
   → Calcular A_p, V_sw, ε, k

2. CALCULAR MASA (una vez)
   → m = (P_atm · V_total) / (R · T_amb)

3. ENCENDER MOTOR Y CAPTURAR DATOS
   → T_H, T_L, P_inst, RPM (Arduino)
   → Convertir a Kelvin y Pascales absolutos

4. CALCULAR POTENCIA TEÓRICA (Schmidt)
   → τ = T_H / T_L
   → P_i = [p_mean · V_sw · f · (τ−1) · δ · sin(θ)] / [1 + √(1−δ²)]

5. CONSTRUIR DIAGRAMA P-V REAL
   → Calcular V_inst para cada ϕ
   → Graficar P vs V en Excel
   → Integrar con Regla del Trapecio → W_neto

6. VALIDAR
   → η_C = 1 − T_L/T_H
   → W_Beale = 0.015 · p_mean · V_sw · f
   → Comparar: Schmidt vs Real vs Beale

7. ANALIZAR PÉRDIDAS
   → Diferencia teórico-real → fricción + pérdidas térmicas
```

---

*Documento organizado a partir de conversaciones técnicas sobre análisis termodinámico de un motor Stirling Gamma. Contenido deduplicado y estructurado para uso como contexto de IA.*
