# Contexto: PETSc + Kokkos no Cardiax

Análise feita em 17–18/11/2026, branch `kokkos`. Nada foi commitado.

## Hipótese do professor

Basta trocar o tipo das matrizes e vetores (`petsc_matrix`/`petsc_vector`) para o Cardiax rodar em paralelo com Kokkos.

## Conclusão

Só vale para o que o PETSc faz. Com `-vec_type kokkos -mat_type aijkokkos`, o solver linear e alguns produtos internos do Newton vão para a GPU, sem mudar código, porque `petsc::Matrix`/`petsc::Vector` já chamam `MatSetFromOptions`/`VecSetFromOptions`.

O resto fica na CPU: montagem por elemento (Armadillo), lei constitutiva, ODEs celulares, BFGS e E/S.

## Ambiente

- **`cardiax_env`:** PETSc 3.19.6 com CUDA 12.9 + Kokkos 4.0 + Kokkos Kernels (sm_86), AMGX 2.5.0, MPICH 4.3 do conda-forge. O PETSc não tem hypre. O `build/` foi compilado com AMGX e PETSc.
- **`install_deps.sh`:** o PETSc com Kokkos é o padrão. `--petsc-no-kokkos` compila só para CPU. Sem GPU detectada e sem `--cuda-arch`, o script cai sozinho para PETSc só CPU e pula o AMGX.
- **A receita `recipes/petsc_custom` tem vários contornos:**
  - uma pasta CUDA montada pelo build, com um script envolvendo o `nvcc` e `-Wno-deprecated-gpu-targets`;
  - libs CUDA passadas explicitamente, porque o CUDA 12.9 não tem mais `libnvToolsExt`;
  - MPICH do conda-forge no lugar do `--download-mpich`;
  - sem hypre;
  - `LDFLAGS` com `-rpath-link`;
  - patch `t.get<N>()` → `thrust::get<N>(t)`;
  - compilação paralela limitada a RAM/3 GB, porque com 12 jobs a máquina de 15 GB travou.
- **Para rodar:** `-linsolver petsc -vec_type kokkos -mat_type aijkokkos -use_gpu_aware_mpi 0`.

## Mudança no código

Só `src/linalg/petsc_matrix.cpp` (`Matrix::create`): `MatSetFromOptions` antes da pré-alocação e `MatSetUp` depois. Sem isso, o tipo `aijkokkos` perdia a pré-alocação e a montagem ficava 2× mais lenta. Sem flags, o comportamento é idêntico.

- `run_tests --no-gpu`: 12 de 14 passam. `test_app_nonlinearelas` e `test_app_coupled` falham em comparações com o baseline com e sem essa mudança, provavelmente por causa do ambiente novo.
- Os blocos 3×3 para o AMGX foram implementados e depois desfeitos.

## Resultados

Solver na CPU = 1 núcleo, PETSc serial; montagem com 12 threads OpenMP.

| Caso | Solver | CPU | Kokkos |
|---|---|---|---|
| Poisson `hex32` (36 mil nós) | CG + Jacobi | 17,8 ms | 35,8 ms (GPU perde) |
| Poisson `hex126` (2 M nós) | CG + Jacobi | solve 4,4 s / total 25,0 s | solve 0,41 s / total 21,6 s |
| Monodomain cuboid (69 mil nós, 10 ms) | CG + Jacobi | solve 6,5 s | solve 1,0 s (com o PETSc CUDA do conda-forge) |
| nonlinearelas prob2 (2.925 incógnitas) | GMRES + GAMG, rtol 1e-5, restart 100 | 5,6 s | 8,0 s (GPU perde) |
| nonlinearelas prob1 (36.663 incógnitas) | GMRES + GAMG, rtol 1e-5, restart 100 | solve 155 s / total 177 s | solve 28 s / total 48 s |
| `cardiac_cycle` pvloop, 50 ms | GMRES + GAMG, rtol 1e-5, restart 100 | solve 118 s / total 177 s | solve 26 s / total 96 s |
| `cardiac_cycle` pvloop, 50 ms | CG + ICC(0) | 598 s | 394 s (o ICC roda na CPU) |
| `cardiac_cycle` pvloop, 50 ms | AMGX `CG_DILU` | — | 82,6 s, **sem convergir** |

## Pontos importantes

- **Problemas pequenos:** a GPU perde. O ganho aparece a partir de algumas dezenas de milhares de incógnitas.
- **Depois que o solver vai para a GPU, a montagem e as ODEs dominam o tempo.** O próximo passo seria Kokkos nas ODEs e montagem direto na GPU com `MatSetValuesCOO`.
- **Convergência da mecânica:**
  - GMRES + GAMG com `rtol 1e-8` não converge;
  - com `rtol 1e-5` e restart 100 converge, mas com algum não determinismo (uma execução do prob1 quebrou);
  - o Cardiax não passa ao GAMG os modos de corpo rígido (`MatSetNearNullSpace`).
- **AMGX:**
  - o `CG_DILU` bate nas 2.000 iterações na maioria dos solves, porque a tolerância é absoluta (1e-5) e o Cardiax não verifica se o AMGX convergiu;
  - o `FGMRES_AGGREGATION_DILU.json` não tem `store_res_history` e, mesmo corrigido, não converge;
  - o callback de mensagens do AMGX no Cardiax é vazio, então nada do AMGX aparece no log.
- **Coisas perdidas:** o port das ODEs para Kokkos (`-ode_kokkos`) não existe mais, porque o worktree, os backups e o `~/kokkos` foram apagados.
- **Arquivos de apoio:**
  - `examples/pvloop.xml` tem a curva em segundos; para rodar, foi convertida para ms numa cópia temporária;
  - a malha `cardiax-examples/examples/poisson/unit_cube_hex126.xml` (397 MB) foi gerada nesta análise e não é rastreada pelo git;
  - a pasta `build-cf/` é uma sobra que pode ser apagada.

---

# Análise detalhada do `nonlinearelas` prob1 (18/11/2026)

O caso usa `cardiax-examples/examples/cardiac/mechanics/input_bench_prob1.toml`: 36.663 incógnitas, 10.000 hexaedros com 8 pontos de Gauss, Guccione (incompressível, *mean dilatation*), formulação UL, 10 incrementos de carga e Newton com line search.

- **Solver:** GMRES + GAMG, `rtol 1e-5`, restart 100.
- **Máquina:** i5-11400F, com 6 núcleos físicos e 12 threads lógicas; RTX 3060, cujo FP64 é 1/64 do FP32 (~0,2 TFLOP/s).
- **"CPU"** quer dizer solver PETSc serial (1 núcleo) e montagem com 12 threads OpenMP.

## Instrumentação

Ficava em `src/util/mech_profile.hpp` (só header) e era ligada com `MECH_PROF=1`. **Foi removida depois da análise**; para medir de novo, seria preciso recriá-la.

- **Arquivos instrumentados:** `nonlinear_elasticity.cpp` (`jacobian`/`evaluate`), `updated_lagrangian.cpp` (`elem_stiff`/`elem_resid`) e `newton_ls.cpp`.
- **Overhead:** ≤ 9% no tempo total; as proporções são confiáveis.
- **Onde ficaram os logs e o `-log_view`:** no scratchpad da sessão (temporário).

## Onde vai o tempo

| Etapa (wall) | CPU | Kokkos |
|---|---|---|
| Total sem profiling | 180,6 s | 48,0 s |
| KSPSolve (50 solves) | 153,6 s (89%) | 30,4 s (59%) |
| `jacobian()` (50 chamadas) | 14,5 s (8%) | 16,4 s (32%) |
| `evaluate()` (110 chamadas; o line search chama mais vezes) | 3,8 s (2%) | 4,3 s (8%) |
| `update`, `converged`, produtos internos | < 0,15 s | < 0,15 s |

Dentro de `jacobian()`, quase tudo é o loop de elementos (13,8 s). A pressão na fronteira leva 0,5 s, Dirichlet 0,09 s, `MatZeroEntries` 0,05 s e `MatAssembly` 0,006 s. O `critical` gasta ~4% do loop.

### `elem_stiff`: 153 s de CPU somado entre threads (≈ 306 µs por elemento com 12 threads)

| Parte | % |
|---|---|
| `calc_fd_elastensor`: 138 chamadas de `strain_energy` por ponto, cada uma aloca `arma::mat` no heap | 51,6 |
| `push_forward` do Tensor4: laço de 8 níveis, 3⁸ = 6.561 multiplicações e somas por ponto | 21,4 |
| `Ke += BᵀDB + HᵀSH` (Armadillo dinâmico) | 15,6 |
| `calc_fd_stress` (12 chamadas de `strain_energy`) | 5,1 |
| cinemática (shape, J, F, B, H) | 2,7 |
| `mean_dilatation` | 2,1 |
| volumétrico, setup, `MaterialData` | 1,4 |

### `elem_resid`: 41 s de CPU

`calc_fd_stress` 41%, cinemática 23%, `mean_dilatation` 18%, resto 18%.

Há dois desperdícios no `elem_resid` de `updated_lagrangian.cpp`:

- `calc_B_matrix` é chamado duas vezes seguidas;
- `mean_dilatation` monta uma Ke que o resíduo descarta.

### Escalabilidade de `jacobian()` com OpenMP (tempo por chamada)

| Threads | 1 | 2 | 4 | 6 | 12 |
|---|---|---|---|---|---|
| Tempo | 1,91 s | 0,98 s | 0,52 s | 0,40 s | 0,36 s |
| Speedup | 1× | 1,94× | 3,69× | 4,77× | 5,27× |

A escala é quase linear até os 6 núcleos físicos. O hyperthreading dá só +10%: o custo por elemento passa de 181 para 364 µs.

### Solver linear

| | CPU | Kokkos |
|---|---|---|
| Iterações de KSP no total (média por solve) | 14.754 (295) | 15.009 (300) |
| Tempo por iteração | 10,2 ms | 2,0 ms |
| `MatMult` (inclui o smoother do GAMG) | 117 s | ~14 s |
| Ortogonalização do GMRES | 17,9 s | ~5 s |
| `PCSetUp` | 3,0 s | ~0,5 s |

- **O GAMG constrói a prolongação uma vez** (`PCGAMG Opt` = 1) e só refaz o produto de Galerkin, então o setup é barato.
- **O custo está nas ~300 iterações por solve**, sinal de um pré-condicionador fraco. Provavelmente falta passar os modos de corpo rígido (`MatSetNearNullSpace`); `petsc::Matrix::setNullSpace` existe mas não é usado aqui.
- **Na GPU, com 36 mil incógnitas, o custo por iteração é dominado por latência de lançamento de kernels.**
- **Memória (pico):** 0,41 a 0,49 GB na CPU e 0,64 a 0,67 GB com Kokkos.
- **Não determinismo:** uma de 3 execuções na CPU abortou com breakdown do GMRES (`KSP reason -5`) no incremento 3.

## Conclusões para a GPU

1. **Portar primeiro a lei constitutiva e o kernel do elemento** (~90% de `jacobian`/`evaluate`). O piso teórico na RTX 3060 é ~30 ms por jacobiano, contra ~300 ms hoje; na prática eu esperaria de 3 a 6×.
2. **Melhorias que valem para a CPU e para a GPU** (e que o port exige de qualquer forma):
   - tangente analítica do Guccione (`piola2_stress` analítico já existe);
   - `push_forward` fatorado em 4 contrações (972 operações em vez de 6.561);
   - arrays fixos no lugar de `arma::mat`, e material sem função virtual.
3. **No prob1, mesmo zerando a montagem, o total com Kokkos cai só para ~30 s.** Daí em diante o que manda é reduzir as iterações do solver (near null space, smoother).

---

# Montagem sem região crítica: COO (18/11/2026)

## O que é

O COO (*coordinate format*) é um recurso do PETSc, não do Kokkos: `MatSetPreallocationCOO` + `MatSetValuesCOO`.

1. **Uma vez só**, o PETSc recebe a lista de pares (i, j) de todos os elementos, com repetições permitidas.
2. **A cada jacobiano**, recebe um vetor de valores na mesma ordem e soma os repetidos sempre na mesma ordem.

Cada elemento escreve no seu próprio trecho do vetor, então o `critical` deixa de existir. É o mesmo padrão de um kernel GPU. Com `aijkokkos`, o `MatSetValuesCOO` aceita o vetor já na memória da GPU.

## Implementação

A flag `-mech_assembly critical|coo` escolhe o caminho. O padrão é `critical`, então o comportamento antigo não muda.

- **`petsc::Matrix`:** ganhou `set_preallocation_coo(coo_i, coo_j)` e `set_values_coo(v, mode)`.
- **`NonlinearElasticity::jacobian_coo`:**
  - o padrão é montado na primeira chamada: blocos de 24×24 por elemento e depois blocos nu×nu da fronteira (5,9 M entradas no prob1);
  - o loop OpenMP copia Ke para `coo_v[e*576 ...]`;
  - a fronteira é preenchida em série no fim do buffer;
  - `MatSetValuesCOO(INSERT_VALUES)` dispensa o `MatZeroEntries`; depois vem Dirichlet.
- **`NonlinearElasticity::evaluate_coo`:**
  - o loop OpenMP grava o Re de cada elemento num buffer;
  - um gather em ordem fixa de elementos soma em vetores locais;
  - depois vem um `VecSetValues` só; a pressão na fronteira fica igual à de `evaluate()`.

## Resultados

Com o solver na GPU, para isolar a montagem, que roda na CPU de qualquer forma:

| | critical a / b | coo a / b | critical, 6 thr | coo, 6 thr |
|---|---|---|---|---|
| `jacobian()` por chamada | 0,319 / 0,365 s | 0,322 / 0,355 s | 0,444 s | 0,405 s |
| Inserção (tempo de CPU somado) | 11,7 / 14,5 s | 0,34 / 0,38 s (cópia para o buffer) | 7,0 s | 0,19 s |
| `MatSetValuesCOO` / `MatAssembly` (wall, total) | 0,009 s | 0,34 s | 0,007 s | 0,30 s |
| Pressão na fronteira (`kpress`) | 0,68 / 0,77 s | 0,25 / 0,27 s | 0,69 s | 0,19 s |
| Dirichlet | 0,095 s | 0,25 / 0,28 s | 0,10 s | 0,23 s |
| `evaluate()` por chamada | 38,6 / 42,8 ms | 37,1 / 43,8 ms | 48,5 ms | 41,6 ms |
| Inserção / gather do resíduo | 3,1 / 3,4 s de CPU | 0,11 / 0,14 s de wall | 1,6 s de CPU | 0,10 s |
| Memória (pico) | 0,67 GB | 0,78 GB (+105 MB) | 0,66 GB | 0,77 GB |
| `MatSetPreallocationCOO` (1×) | — | 0,35 s | — | 0,36 s |

- **12 threads:** a diferença fica dentro do ruído entre execuções (±7%; o tempo de CPU de `elem_stiff` varia de 158 a 197 s entre execuções iguais).
- **6 threads:** o `coo` é ~9% mais rápido no jacobiano e ~14% no resíduo.
- **O `critical` custava pouco** (~4% do loop), então não se esperava um ganho grande de velocidade. O ganho do COO está no determinismo e em deixar a estrutura pronta para a GPU.
- **Dirichlet (`MatZeroRowsColumns`) ficou mais lento na matriz COO**, de 0,1 para 0,25 s no total. Ainda não investiguei.

## Determinismo

Teste com o solver PETSc serial na CPU, 2 incrementos, duas execuções de cada:

| Comparação | Histórico de Newton/KSP | Diferença máxima no deslocamento final (relativa a max\|u\| = 3,19) |
|---|---|---|
| critical a × critical b | diferente | 3,6e-6 |
| **coo a × coo b** | **idêntico** | **0 (h5 idêntico bit a bit)** |
| critical × coo | diferente | 1,9e-6 a 5,5e-6 |

- **O COO é determinístico.** O `critical` não é, porque a ordem das somas depende das threads.
- **As diferenças entre `critical` e `coo`** têm a mesma ordem de grandeza da variação entre duas execuções `critical`. São compatíveis com o `rtol 1e-5` do KSP.
- **Com o solver na GPU (`aijkokkos`) a execução continua não determinística, mesmo com COO.** As duas execuções `coo` saem idênticas no 1º passo de Newton e divergem a partir do 2º, logo depois do primeiro KSPSolve. O não determinismo vem do solver na GPU (reduções e atomics), não da montagem.

## Kokkos no host

O Kokkos do `cardiax_env` (vindo do PETSc) tem só os backends **Serial e CUDA, sem OpenMP**. Um `Kokkos::parallel_for` hoje rodaria em 1 thread na CPU ou na GPU. Para ter Kokkos com threads seria preciso recompilar o Kokkos ou o PETSc com OpenMP. O Cardiax ainda não linka Kokkos.

## COO como padrão (18/11/2026)

O caminho com `critical` e a flag `-mech_assembly` foram removidos. `NonlinearElasticity::jacobian()`/`evaluate()` agora são a versão COO.

- **Padrão refeito por matriz:** o padrão COO é refeito se outra matriz for passada (o código guarda o handle `Mat` em `coo_mat`).
- **`#ifdef USE_BFGS` removido:** o bloco nunca era definido e saiu junto.
- **prob1 (2 incrementos, solver na CPU):** saída bit a bit idêntica à execução `-mech_assembly coo` anterior.
- **`run_tests --no-gpu`:** 12 de 14 passam. `test_app_nonlinearelas` e `test_app_coupled` continuam falhando, como antes da mudança, por comparação com o baseline. As diferenças relativas ficam entre 1e-5 e 8e-4, contra tolerâncias de 1e-6 a 1e-4. Não confirmei se são exatamente os mesmos números de antes.

## Desperdícios do `elem_resid` corrigidos (18/11/2026)

Em `updated_lagrangian.{hpp,cpp}`:

- a chamada duplicada de `calc_B_matrix` saiu;
- `mean_dilatation` recebe `arma::mat *Ke`: o resíduo passa `nullptr` e só calcula a pressão, sem montar a Ke de 24×24.

prob1, 2 incrementos, com o solver do próprio TOML (PETSc LU):

- **Saída:** histórico de Newton idêntico e `h5diff` sem nenhuma diferença.
- **Tempo** (timer `Residual`, 44 chamadas): antes 1,75 / 1,47 s, depois 1,50 / 1,60 s. A diferença fica dentro do ruído; o custo do resíduo está no `calc_fd_stress`.

# `evaluate`/`jacobian` em Kokkos (18/11/2026)

## Ambiente

- **Receita do PETSc:** `--with-openmp=1`. O Kokkos agora tem Serial + OpenMP + CUDA. Pacote `kokkos_2`, marcador `kokkos-omp-sm86`.
- **`cuda-nvcc=12` no `cardiax_env`:** entra pelo `install_deps.sh`, porque o `nvcc_wrapper` precisa dele. Ele rebaixa o GCC do env de 16 para 14, o limite do nvcc 12.9.
- **Caminhos do CUDA:** o `KokkosConfig.cmake` instalado tinha caminhos do env de build do conda. O CMake do Cardiax chama `find_package(CUDAToolkit)` antes do Kokkos, e a receita agora corrige esses caminhos.
- **Flags do PETSc:** o PETSc com OpenMP põe `-fopenmp` no `PETSC_CFLAGS_OTHER`. O CMake separa as `-D` das outras opções.

## Código

- **`src/pdes/kokkos/mech_kokkos.{hpp,cpp}`:** biblioteca compartilhada `MechKokkos`, a única compilada com `nvcc_wrapper`.
  - Kernel UL + Guccione: mean dilatation, Ta e Ka, com as mesmas diferenças finitas e o `push_forward` fatorado. Uma thread por elemento, Ke direto no vetor COO.
  - Usa o Kokkos do PETSc (`PetscKokkosInitializeCheck`). Desliga `use_gpu_aware_mpi` se a opção não foi passada.
- **Ganchos `kernel_residual`/`kernel_stiffness`:** são virtuais em `NonlinearElasticity` e implementados no UL. O `jacobian()` agora monta a fronteira antes dos elementos.
- **Flags:**
  - `-mech_kokkos 0|1|2`: 0 = laço OpenMP antigo (padrão), 1 = GPU, 2 = OpenMP do Kokkos;
  - `-mech_kokkos_check 1`: compara cada Ke/Re com o caminho Armadillo.
- **Cobertura:** só Guccione 3D com 4, 8, 10 ou 27 nós por elemento; fora disso volta ao laço antigo.

## Validação (prob1, 2 incrementos, LU do TOML)

- **Contra o caminho Armadillo:** Ke difere em ~1e-9 relativo e Re em ~2e-8 (arredondamento amplificado pelas diferenças finitas).
- **Resultado final:** mesmo número de iterações de Newton. Deslocamento, tensão e deformação finais ficam a ~2e-8 relativo nos modos 1 e 2, inclusive com `aijkokkos`.
- **`run_tests --no-gpu`:** as mesmas 2 falhas de baseline de antes.

| por chamada | modo 0 (antigo) | modo 2 (Kokkos OpenMP, 12 thr) | modo 1 (CUDA) | modo 1 + `aijkokkos` |
|---|---|---|---|---|
| `jacobian()` | 302 ms | 128 ms (kernel 80) | 87 ms (kernel 42) | 71 ms (kernel 41) |
| `evaluate()` | 32,6 ms | 19,7 ms (kernel 7,3) | 12,2 ms (kernel 3,3) | 12,3 ms |

## Achado

No Guccione com vários materiais, o vetor `parameters` só tem 4 entradas, mas o `strain_energy` lê `parameters[5]`, fora do vetor. O kernel usa o `kappa` nesse lugar (`Guccione::energy_K()`).

## Arquivos alterados nesta etapa (nada commitado)

| Arquivo | Mudança |
|---|---|
| `src/pdes/kokkos/mech_kokkos.hpp` (novo) | Interface do kernel (`mechk::ElasticityKernel`, `Setup`, `State`, `Output`), sem incluir o Kokkos. API em fases: `set_state`, `run_residual`/`get_residual`, `run_stiffness`/`get_stiffness_outputs`, `coo_values`/`copy_coo_values`. |
| `src/pdes/kokkos/mech_kokkos.cpp` (novo) | Funções de dispositivo (energia do Guccione com termo ativo e Ka, tensão e tangente por diferenças finitas, `push_forward` fatorado, Voigt, matriz B) e o `ElemKernel` por elemento. Templates no espaço de execução e em NEN (4/8/10/27). Também faz a inicialização via PETSc e o hook de finalize. |
| `src/pdes/updated_lagrangian.hpp/.cpp` | Desperdícios do `elem_resid` corrigidos (`calc_B_matrix` duplicado; `mean_dilatation` com `Ke` opcional). Implementação de `kernel_residual`/`kernel_stiffness`, com `kernel_ready` (lê a flag e monta o elemento de referência e a conectividade), `kernel_state`, `kernel_copy_F` e `kernel_compare` (`-mech_kokkos_check`). Seções de timer "estado/kernel/retorno/COO Kokkos". |
| `src/pdes/nonlinear_elasticity.hpp/.cpp` | Ganchos virtuais `kernel_residual`/`kernel_stiffness`. O `evaluate()`/`jacobian()` só usam o laço OpenMP quando o gancho devolve false. O `jacobian()` monta a fronteira antes dos elementos. |
| `src/pdes/materials/guccione.hpp` | `region_params(marker, p[4])` e `energy_K()` para o kernel. |
| `CMakeLists.txt` | `option(ENABLE_KOKKOS)`, `find_package(CUDAToolkit)` + `find_package(Kokkos)`, checagem de `nvcc`/`nvcc_wrapper`. As flags do `PETSC_CFLAGS_OTHER` são separadas entre `-D` e opções. |
| `src/pdes/CMakeLists.txt` | Biblioteca compartilhada `MechKokkos` (Kokkos PRIVATE, `kokkos_compilation` com `nvcc_wrapper`), linkada ao `PDE` com `CARDIAX_KOKKOS`. |
| `recipes/petsc_custom/build.sh` | `--with-openmp=1`; `sed` nos caminhos do CUDA dentro do `KokkosConfig.cmake` instalado. |
| `recipes/petsc_custom/meta.yaml` | Build number 2. |
| `install_deps.sh` | Variante `kokkos-omp-sm<arch>`; `cuda-nvcc=12` no `conda create` quando o PETSc tem Kokkos. |

Fora do repositório: o `cardiax_env` foi recriado com `./install_deps.sh` (PETSc `kokkos_2`), e o `cuda-nvcc=12` foi instalado nele à mão (isso rebaixou o GCC de 16 para 14). O `build/` foi apagado e recompilado do zero.

## Testes feitos

1. **Desperdícios do `elem_resid`:** prob1, 2 incrementos, LU, binário antes × depois. Histórico de Newton idêntico e `h5diff` sem diferenças. O tempo ficou dentro do ruído.
2. **`-mech_kokkos 2 -mech_kokkos_check 1`:** todas as Ke/Re comparadas com o Armadillo durante o prob1. Diferença relativa de ~1e-9 na Ke e ~2e-8 no Re.
3. **Modos 0, 2 e 1** (e 1 com `-mat_type aijkokkos -vec_type kokkos -use_gpu_aware_mpi 0`), prob1 com 2 incrementos:
   - mesmas 17 iterações de Newton;
   - deslocamento, tensão e deformação finais a 1e-8–3e-8 relativo do modo 0;
   - tempos na tabela acima.
4. **`./run_tests.sh --no-gpu`:** 12 de 14 passam. As falhas (`test_app_nonlinearelas`, `test_app_coupled`) são as mesmas de baseline de antes.

## Não testado

- `cardiac_cycle`/`electromech` com `-mech_kokkos`, incluindo vários materiais, Ka e AL.
- Tetraedros (4 e 10 nós) e Q2 (27 nós).
- Problemas com mais de 10 mil elementos.

# Dados residentes no espaço do kernel (18/11/2026)

## Mudança (mínima, sem flag nova)

- **Saídas ficam no espaço do kernel durante o Newton:** `kernel_residual`/`kernel_stiffness` não baixam mais F, `ep`, `eJ`, `stress`, `strain`. O resíduo só traz o Re.
- **`UpdatedLagrangian::kernel_sync_host()`:** baixa tudo e preenche `vecF`, `stressdb`, `straindb`, `ep`, `eJ`. É chamado logo depois de `nls->solve()` em `UpdatedLagrangian::solve()`. Todos os consumidores no host (saída, `al_augment`, stretch da fibra, `cardiac_cycle`, `electromechanic`) rodam depois disso. Sem Kokkos, é vazio.
- **Dados estáticos** (fibras, `matprm`, `ta_scale`, `vol0`) são enviados uma vez por `solve()` (`kk_static_dirty`). Em `mechk::State`, `nullptr` nesses campos mantém o que já está no espaço do kernel. `x`, Ta, Ka e `lamprev` continuam indo a cada chamada.
- **`ElasticityKernel::get_outputs()`** (novo): F/ep/eJ da última chamada e tensão/deformação do último resíduo.
- **Timers novos:** `Stiffness: padrao COO`, `Stiffness: fronteira`, `Stiffness: Dirichlet`, `Residual: montagem host`, `Kokkos: sincroniza host`.
- No OpenMP (modo 2), o espaço do kernel é a RAM, então a sincronização é uma cópia host→host feita uma vez por `solve()`.

## Resultados (prob1, 2 incrementos, LU, `aijkokkos`), por chamada

| | antes | depois |
|---|---|---|
| `evaluate()`, modo 1 | 12,1 ms (retorno 6,1) | **5,7 ms** (kernel 3,2; montagem host 2,1; retorno 0,24) |
| `jacobian()`, modo 1 | 71,5 ms (retorno 2,1) | 68,2 ms |
| `evaluate()`, modo 2 | 18,6 ms | 10,7 ms |
| `jacobian()`, modo 2 | 115,8 ms | 113,0 ms |
| sincronização (por `solve()`) | — | 7,5 ms |

Divisão do `jacobian()` no modo 1 depois da mudança: kernel 41,4 ms; `padrao COO` 18,7 ms (é 0,32 s **uma vez só**, dividido por 17 chamadas); Dirichlet 4,4; fronteira (`kpress`, CPU) 3,0; `MatSetValuesCOO` 0,45; estado 0,18. Sem o custo único, ~50 ms, com o kernel em ~84%.

- **Validação:** histórico de Newton do modo 1 idêntico ao de antes da mudança. Tensão/deformação finais a 1e-8–4e-8 do modo 0, e deslocamentos a ~1e-6 do máximo. A mesma ordem aparece entre o modo 0 com e sem `aijkokkos` (4e-8 / 1e-8), então é tolerância do Newton e arredondamento, não erro.
- **`run_tests --no-gpu`:** as mesmas 2 falhas de baseline.
- **Bancada:** `build/bench_kokkos/` (logs `base_m*` = antes, `new_m*`/`v_m*` = depois).

# Rodada antigo × atual (19/11/2026)

Casos: `nonlinearelas` prob1 completo (10 incrementos) e `cardiac_cycle` com `examples/pvloop.xml` (curva convertida para ms numa cópia), ToRORdLand, `-t 50`. A malha do pvloop tem 49.174 tetraedros (4 nós, 1 ponto de integração), dois materiais Guccione e mola.

- **antigo:** `-mech_kokkos 0` + AMGX `CG_DILU`;
- **GPU + AMGX:** `-mech_kokkos 1` + AMGX `CG_DILU`;
- **100% Kokkos:** `-mech_kokkos 1 -linsolver petsc -vec_type kokkos -mat_type aijkokkos -ksp_type gmres -pc_type gamg -ksp_rtol 1e-5 -ksp_gmres_restart 100`.

| wall | antigo | GPU + AMGX | 100% Kokkos |
|---|---|---|---|
| nonlinearelas prob1 | 38,8 s | 26,4 s | 35,4 s |
| ↳ resíduo + rigidez | 17,7 s | 4,1 s | 3,6 s |
| ↳ resto (solver, E/S) | ~21 s | ~22 s | ~32 s |
| cardiac_cycle 50 ms | 61,5 s | 33,6 s | 54,4 s |
| ↳ resíduo + rigidez | 39,8 s | 9,6 s | 8,7 s |
| ↳ resto (solver, células, E/S) | ~22 s | ~24 s | ~46 s |

- **AMGX `CG_DILU`:** bate nas 2.000 iterações em quase todo solve, sem convergir (87–129 mil iterações no total), e mesmo assim é mais rápido que o GMRES + GAMG, que converge (15 mil e 22 mil iterações, máximo 467).
- **Com AMGX, o modo 1 baixa o COO inteiro** para o host a cada jacobiano: `COO Kokkos` 2,8 s no cardiac_cycle, contra 0,01 s com `aijkokkos`.
- **Com `-vec_type kokkos`, a montagem do resíduo no host fica mais lenta** (3,7 contra 2,6 s), por causa dos `r.add` entrada a entrada, e o Dirichlet também (0,45 contra 0,15 s).
- **Bug de vários materiais:** no pvloop, `-mech_kokkos_check` mostra a Ke do kernel ~99% diferente da Ke do Armadillo, com o Re igual em J = 1. Causa: no `Guccione` de vários materiais, `strain_energy` lê `parameters[5]` fora do vetor (na prática ~0), e o kernel usa `kappa` = 200.000. O `p_LV` do 1º passo difere ~11% e o V_LV ~0,1%. Os modos 0 e 1 resolvem físicas diferentes nesse caso até o bug ser corrigido.
- **Pasta das rodadas:** scratchpad da sessão (temporário).
