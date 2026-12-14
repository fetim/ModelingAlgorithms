# Guidelines para Agente de IA / Vibe Coding (CONTEXT.md)

## 1. Visão Geral do Projeto
Simulador de propagação de ondas sísmicas de alta performance em C++20 e CUDA, direcionado para ambiente Linux (WSL2).
O projeto evoluirá em etapas:
1. **Onda Acústica 2D** (Densidade constante + CPML)
2. **Onda Acústica 3D**
3. **Onda Elástica**
4. **Imageamento (RTM)** e **Inversão (FWI)**

---

## 2. Stack Tecnológica & Ferramentas
- **Linguagem:** C++20, CUDA C++ (compilador `nvcc`)
- **Sistema de Build:** CMake (>= 3.22)
- **Plataforma Target:** Ubuntu/Debian no WSL2 (com CUDA Toolkit)
- **Testes Unitários:** GoogleTest / CTest
- **Profiling & Diagnóstico:** `nsys` (Nsight Systems), `ncu` (Nsight Compute), `cuda-memcheck` / `compute-sanitizer`
- **I/O:** Formatos Binários Raw / SEGY / HDF5

---

## 3. Diretrizes de Arquitetura e Código
1. **Estrutura Modular:**
   - `include/core/`: Gerenciamento de malhas (Grids), parâmetros de entrada e buffers RAII.
   - `include/solvers/`: Interfaces dos propagadores de onda (`AcousticSolver2D`, `ElasticSolver2D`).
   - `src/solvers/cuda/`: Implementação dos kernels CUDA (`.cu`) e invocações de GPU.
   - `src/utils/`: Macros de tratamento de erro, temporizadores de alta precisão e I/O.
   - `tests/`: Testes unitários para validação do estêncil e soluções analíticas.

2. **Layout de Memória & GPU Coalescing:**
   - Todas as malhas 2D/3D DEVEM usar vetores 1D lineares contíguos (`idx = x + y * Nx + z * Nx * Ny`).
   - A dimensão `X` deve ser sempre o índice de variação mais rápida para garantir o **memory coalescing** no acesso das threads da GPU.

3. **Boas Práticas de CUDA:**
   - OBRIGATÓRIO: Envolva todas as chamadas de API CUDA com a macro `CUDA_CHECK(call)`.
   - Mantenha kernels em arquivos `.cu` e exponha apenas classes C++ puras nos headers (`.hpp`).
   - Armazene coeficientes de estêncil e parâmetros de amortecimento CPML em memória constante (`__constant__`).
   - Otimize para largura de banda de memória: utilize **Shared Memory** ou **Register Tiling** para os estênceis de diferenças finitas.
   - Evite alocações dinâmicas (`cudaMalloc`) dentro do loop temporal. Aloque buffers no momento de inicialização.

4. **Regras Físicas e Geofísicas:**
   - Calcule e valide a condição de estabilidade CFL (*Courant-Friedrichs-Lewy*) antes de iniciar a simulação temporal.
   - Aplique bordas absorventes CPML para evitar reflexões nas fronteiras do domínio.
   - Projete o armazenamento do campo de ondas para suportar propagação direta (*forward*) e regressiva (*backward*), essencial para RTM e FWI.

---

## 4. Estilo de Código e Convenções
- **Padrão C++:** C++20.
- **Nomenclatura:**
  - Classes/Structs: `PascalCase` (ex: `AcousticSolver2D`).
  - Funções e Variáveis: `snake_case` (ex: `propagate_step`, `wavefield_p`).
  - Constantes e Macros: `ALL_CAPS` (ex: `MAX_STENCIL_ORDER`, `CUDA_CHECK`).
- **Lançamento de Kernels:** Configure dimensões de bloco de forma explícita (`dim3 block(16, 16); dim3 grid((Nx + block.x - 1)/block.x, ...)`).

### 5. Configuração de GPUs Alvo (Compilação Multi-Arquitetura)
- Suportar desenvolvimento local e deploy em cluster:
  - GTX 1050 Ti (Pascal - CC 6.1)
  - RTX 4000 (Turing CC 7.5 / Ada Generation CC 8.9)
  - H100 (Hopper - CC 9.0)

Configure no CMakeLists.txt:
set(CMAKE_CUDA_ARCHITECTURES "61;75;89;90")

DIRETRIZES DE PRECISÃO E ARQUITETURA:
- Por padrão, utilize precisão simples (`float` / FP32) para garantir alta performance na GTX 1050 Ti e RTX 4000.
- Requisito de Código: Estruture as classes e kernels utilizando C++ Templates (ex: `template <typename T = float> class AcousticSolver2D`) para que possamos alternar facilmente para `double` (FP64) quando for executar na H100 sem precisar reescrever os kernels.
---

## 5. Comandos de Build, Teste e Profiling

### Compilação:
```bash
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
```

### Executar Testes:
```bash
ctest --test-dir build --output-on-failure
```

### Análise de Performance (GPU Profiling):
```bash
# Profiling de Timeline (Nsight Systems)
nsys profile --stats=true ./build/bin/seismic_sim

# Profiling detalhado de Kernel CUDA (Nsight Compute)
ncu --target-processes all ./build/bin/seismic_sim
```