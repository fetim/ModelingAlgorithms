# Especificação Matemática e Física (SPEC.md)

## 1. Equação da Onda Acústica 2D (Densidade Constante)

$$\frac{1}{c^2(x,z)} \frac{\partial^2 p}{\partial t^2} = \frac{\partial^2 p}{\partial x^2} + \frac{\partial^2 p}{\partial z^2} + s(x,z,t)$$

Onde:
- $p(x,z,t)$: Campo de pressão acústica.
- $c(x,z)$: Modelo de velocidade da onda P.
- $s(x,z,t)$: Termo de fonte (ex: Ricker wavelet).

---

## 2. Discretização por Diferenças Finitas (FD)
- **Tempo:** Esquema centrado de 2ª ordem.
- **Espaço:** Esquema centrado de  8ª ordem.

### Atualização Temporal:
$$p^{n+1}_{i,j} = 2p^n_{i,j} - p^{n-1}_{i,j} + c_{i,j}^2 \Delta t^2 \left[ \text{Stencil}_x(p^n)_{i,j} + \text{Stencil}_z(p^n)_{i,j} + s^n_{i,j} \right]$$

---

## 3. Condição de Estabilidade e Dispersão Numérica

1. **Condição CFL (Estabilidade Temporal):**
   $$\Delta t \le \gamma \cdot \frac{\min(\Delta x, \Delta z)}{v_{\max}}$$
   Onde $\gamma \approx 0.25$ para estêncil espacial de 8ª ordem e temporal de 2ª ordem.

2. **Critério de Dispersão Espacial:**
   $$\min(\Delta x, \Delta z) \le \frac{v_{\min}}{10 \cdot f_{\max}}$$
   Garantir pelo menos 10 pontos de grade por comprimento de onda mínimo.