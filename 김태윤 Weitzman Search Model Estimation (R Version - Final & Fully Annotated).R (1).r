# ==============================================================================
# Weitzman Search Model Estimation (R Version - Final & Fully Annotated)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP & SETTINGS (기본 설정 및 라이브러리 로드)
# ------------------------------------------------------------------------------

# [패키지 로드]
# 'matrixStats': 행렬의 열/행 단위 누적 최대값(colCummaxs)을 빠르게 계산하기 위해 필수
if(!require(matrixStats)) install.packages("matrixStats")
library(matrixStats)

# [Z값 계산 알고리즘 선택]
# "newton": 뉴턴-랩슨법 (미분을 이용해 해를 찾음. 빠르고 정확함. 권장)
# "lookup": 미리 만든 표에서 찾음 (직관적이나 정밀도 오차 존재)
# "contraction": 수축 사상 (안정적이나 속도가 느림)
METHOD_TO_USE <- "newton"

# [시뮬레이션 및 추정 파라미터 설정]
S_ITER <- 5        # 전체 반복 횟수 (Seed를 1번부터 5번까지 바꿔가며 5번 실험)
D_DRAWS <- 100     # 가상 적분(Monte Carlo Integration)을 위한 난수 개수 (100개 시나리오)
N_CONS <- 1000     # 가상의 소비자 수 (1000명)
N_PROD <- 5        # 제품 수 (1번: Outside Option(안 사는 경우), 2~5번: 실제 제품)
TRUE_PARAM <- c(1, 0.7, 0.5, 0.3, -3) # 우리가 맞춰야 할 정답 [Beta1, Beta2, Beta3, Beta4, Log(Cost)]

# [Kernel Smoothing Parameter]
# Weitzman 모델은 "검색한다/안 한다(1/0)"처럼 불연속적인 함수라 미분이 불가능합니다.
# 이를 부드러운 곡선(exp 함수)으로 근사해서 미분 가능하게(Smoothing) 만드는 계수입니다.
# 값이 클수록(음수 쪽으로) 원래의 계단 모양 함수에 가까워져 정확해지지만, 계산은 불안정해질 수 있습니다.
# 순서: [1.순서규칙, 2.멈춤규칙, 3.시작규칙, 4.선택규칙] (참고: 논문 202페이지)
SCALING_VEC <- c(-25, -5, -5, -6) 


# ------------------------------------------------------------------------------
# 1. Z-Calculation Engine (Weitzman의 예약 가격 Z 계산기)
# ------------------------------------------------------------------------------

# [1-1. 정답표 생성 함수 (Lookup 방식용)]
# 매번 적분을 계산하기 힘들 때를 대비해, 미리 m(예약효용)과 c(비용)의 관계표를 만들어두는 함수
generate_z_table_matlab_logic <- function() {
  
  m_seq <- seq(-3.55, 4, by = 0.001)  # m을 -3.55부터 4.0까지 0.001 간격으로 생성
  c_seq <- numeric(length(m_seq))     # 대응되는 비용(c)을 담을 빈 그릇
  
  # [Weitzman 공식 역산]
  # 공식: c = int_{m}^{Inf} (x - m) f(x) dx
  # 이를 풀면: c = (1 - Phi(m)) * (phi(m)/(1-Phi(m)) - m)
  p_val <- pnorm(m_seq) # Phi(m): 표준정규분포 CDF
  d_val <- dnorm(m_seq) # phi(m): 표준정규분포 PDF
  
  term1 <- 1 - p_val
  term2 <- (d_val / term1) - m_seq
  c_seq <- term1 * term2 # 최종 비용 c 계산
  
  # 계산 중 0으로 나누기 등으로 발생한 NA(결측치)는 비용 0으로 처리
  c_seq[is.na(c_seq)] <- 0 
  
  # m과 c가 짝지어진 데이터프레임(표)을 반환
  return(data.frame(m = m_seq, c = c_seq))
}
# 함수를 실행하여 전역 변수(Z_TABLE_DATA)에 저장 (컨닝 페이퍼 완성)
Z_TABLE_DATA <- generate_z_table_matlab_logic()


# ------------------------------------------------------------------------------
# 1-2. Solver: Lookup Table Method (Vectorized - Super Fast)
# ------------------------------------------------------------------------------
solve_z_lookup <- function(c_vec) {
  # 1. approx 함수를 쓰기 위해 x축(c)을 오름차순으로 정렬
  # (Z_TABLE_DATA는 m 기준이라 c가 뒤집혀 있을 수 있으므로 정렬 필요)
  ord <- order(Z_TABLE_DATA$c)
  table_c <- Z_TABLE_DATA$c[ord]
  table_m <- Z_TABLE_DATA$m[ord]
  
  # 2. 결과 벡터 초기화
  m_res <- numeric(length(c_vec))
  
  # 3. 범위 기준값
  c_min <- min(table_c)
  c_max <- max(table_c)
  
  # 4. [Vectorization] for문 없이 조건별로 한방에 처리
  # MATLAB 코드는 테이블에서 가장 가까운 값을 찾는 방식(Nearest Neighbor)으로 구현
  # Case A: 표 범위 안에 있는 값들 (대부분의 경우) 
  # -> approx 함수가 표 사이의 값을 보간해서(Interpolation) 찾아줌.
  idx_in <- (c_vec >= c_min & c_vec <= c_max)
  if (any(idx_in)) {
    m_res[idx_in] <- approx(x = table_c, y = table_m, xout = c_vec[idx_in], rule = 2)$y
  }
  
  # Case B: 비용이 너무 큰 경우 (표 밖) -> 근사식 m = -c
  idx_high <- (c_vec > c_max)
  if (any(idx_high)) {
    m_res[idx_high] <- -c_vec[idx_high]
  }
  
  # Case C: 비용이 너무 작은 경우 -> 상한선 고정
  idx_low <- (c_vec < c_min)
  if (any(idx_low)) {
    m_res[idx_low] <- 4.001
  }
  
  return(m_res)
}

# [1-3. Solver: Newton Method (미분 사용, 권장)]
# f(m) = c 방정식을 풀기 위해 뉴턴-랩슨 법을 사용 (가장 빠르고 정확)
solve_z_newton <- function(c_vec, tol = 1e-10) {
  m <- rep(0, length(c_vec)) # 초기값을 모두 0으로 설정
  dist <- 10; iter <- 0; max_iter <- 1000 # 반복 설정 (오차, 횟수)
  
  # 오차가 허용치(tol)보다 크고, 최대횟수 미만일 때까지 반복
  while (dist > tol && iter < max_iter) {
    pdf_m <- dnorm(m) # f'(m) 관련 항
    cdf_m <- pnorm(m)
    
    # 분모 계산: 1 - Phi(m)
    denom <- 1 - cdf_m
    denom[denom < 1e-16] <- 1e-16 # 분모가 0이 되어 에러 나는 것을 방지 (안전장치)
    
    # [뉴턴 업데이트 공식] m_new = m - (현재값 - 목표값) / 기울기
    m_new <- (pdf_m - c_vec) / denom
    
    # 가장 큰 오차(변화량) 계산
    dist <- max(abs(m_new - m), na.rm = TRUE)
    m <- m_new   # 값 업데이트
    iter <- iter + 1
  }
  return(m) # 찾은 m값 반환
}

# [1-4. Solver: Contraction Mapping (수축 사상)]
# 반복 대입을 통해 해를 찾는 방식 (속도는 느리지만 수렴이 보장됨)
solve_z_contraction <- function(c_vec, tol = 1e-10) {
  m <- rep(0, length(c_vec))
  dist <- 10; iter <- 0; max_iter <- 1000
  while (dist > tol && iter < max_iter) {
    # 수축 사상 업데이트 식: m = m * Phi(m) + phi(m) - c
    m_new <- m * pnorm(m) + dnorm(m) - c_vec
    dist <- max(abs(m_new - m), na.rm = TRUE)
    m <- m_new; iter <- iter + 1
  }
  return(m)
}

# [1-5. Master Z Function (Z값 계산 총괄 함수)]
# 위에서 정의한 Solver들을 상황에 맞게 호출하고, 최종 Z값을 조립하는 함수
# 입력변수 delta_matrix: 검색 전 총 효용 (delta)
get_z_values <- function(c_vec, delta_matrix, z_method) {
  c_vec_flat <- as.vector(c_vec) # 입력받은 비용을 벡터로 변환
  
  # 사용자가 선택한 방법에 따라 해당 함수 호출
  if (z_method == "lookup") { m_vals <- solve_z_lookup(c_vec_flat)
  } else if (z_method == "newton") { m_vals <- solve_z_newton(c_vec_flat)
  } else if (z_method == "contraction") { m_vals <- solve_z_contraction(c_vec_flat)
  } else { stop("Unknown Z method") } # 모르는 방법이면 에러 발생
  
  # ★★★ [논문 수식 매칭 핵심] ★★★
  # Z_ij = delta_ij (Pre-search Utility) + m(c_i) (Option Value)
  z_matrix <- matrix(m_vals, nrow=nrow(delta_matrix), ncol=ncol(delta_matrix)) + delta_matrix
  return(z_matrix)
}


# ------------------------------------------------------------------------------
# 2. Simulation Code (가상 데이터 생성기 - 논문 변수명 적용)
# ------------------------------------------------------------------------------
# 가짜 데이터를 만드는 함수입니다. (신의 입장에서 생성)
simWeitz_R <- function(N_cons, N_prod, param, seed, z_method) {
  
  set.seed(seed) # 난수 시드 고정 (언제 돌려도 똑같은 데이터가 나오게 함)
  N_obs <- N_cons * N_prod # 전체 데이터 행 개수 (예: 1000명 * 5개 = 5000행)
  
  # [데이터 구조 생성: Long Format]
  # 소비자 ID: 1,1,1,1,1, 2,2,2,2,2 ... 식으로 반복
  consumer <- rep(1:N_cons, each = N_prod) 
  # 제품 ID: 1,2,3,4,5, 1,2,3,4,5 ... 식으로 반복
  prod_id <- rep(1:N_prod, N_cons)         
  
  # [더미 변수 생성] (각 행이 어떤 제품인지 표시)
  outside <- as.numeric(prod_id == 1) # 1번 제품이면 1, 아니면 0 (Outside Option)
  brand1 <- as.numeric(prod_id == 2)
  brand2 <- as.numeric(prod_id == 3)
  brand3 <- as.numeric(prod_id == 4)
  brand4 <- as.numeric(prod_id == 5)
  X <- cbind(brand1, brand2, brand3, brand4) # 설명변수 행렬 X 생성
  
  # [파라미터 분해]
  # 입력받은 param 벡터에서 앞부분은 Beta, 마지막 하나는 Cost
  beta <- param[1:(length(param)-1)]
  c_val <- exp(param[length(param)]) # Cost는 무조건 양수여야 하므로 지수함수(exp) 사용
  c_vec <- rep(c_val, N_obs) # 모든 데이터에 동일한 비용 할당
  
  # ★★★ [효용 함수 생성: 논문 p.170-171 구조] ★★★
  
  # 1. xi (Xi, ξ): 관찰 가능한 평균 효용 (X * beta) 
  # 논문의 psi 부분에 해당 (가격 P가 있으면 -alpha*P 추가됨). 눈에 보이는 스펙 점수.
  xi <- as.vector(X %*% beta) 
  
  # 2. mu (Mu, μ): 검색 전 개인 취향 (Pre-search Shock) 
  # 연구자는 모르지만 소비자는 느낌적으로 아는 호불호. (Unobserved Heterogeneity)
  mu <- rnorm(N_obs) 
  
  # 3. epsilon (Epsilon, ε): 검색 후 알게 되는 진짜 가치 (Post-search Shock)
  # 뜯어봐야 아는 Match Value.
  epsilon <- rnorm(N_obs)
  
  # 4. delta (Delta, δ): 검색 전 총 효용 (Delta = Xi + Mu)
  # 소비자가 제품을 검색하기 전에 예상하는 총 점수. Z값 계산의 기준이 됨.
  # Outside Option(1번)의 효용은 0으로 고정함.
  delta <- (xi + mu) * (1 - outside) 
  
  # 5. u_post (Utility, U): 최종 실현 효용 (U = Delta + Epsilon)
  # 검색 후에 확정되는 최종 만족도. 구매 결정의 기준.
  u_post <- delta + epsilon
  
  # [Z값 계산]
  # Z값은 'delta'를 기준으로 계산됩니다. (Z = delta + m)
  delta_mat <- matrix(delta, ncol=1) # 행렬 계산을 위해 차원 변경
  z_mat <- get_z_values(c_vec, delta_mat, z_method) # Z 계산 함수 호출
  z <- as.vector(z_mat) # 다시 벡터로 풀기
  
  # [Outside Option 우선권 부여]
  # 안 사고 집에 가는 옵션(Outside)은 이미 확보된 것이므로
  # Z값을 100,000(매우 큰 값)으로 줘서 정렬 시 무조건 1등이 되게 만듦 (새치기)
  z <- 100000 * outside + z * (1 - outside)
  
  # [데이터 정렬: Sorting]
  # Z값이 높은 순서대로 줄을 세워야 함 (검색 순서 결정)
  temp_df <- data.frame(consumer, prod_id, outside, X, delta, u_post, z)
  sorted_idx <- integer(N_obs) # 정렬된 인덱스를 담을 빈 그릇
  
  for(i in 1:N_cons) {
    idx_s <- (i-1)*N_prod + 1 # 해당 소비자의 시작 행
    idx_e <- i*N_prod         # 해당 소비자의 끝 행
    # 구역 내에서 Z값 내림차순(decreasing=TRUE) 정렬 후 인덱스 저장
    sorted_idx[idx_s:idx_e] <- (idx_s - 1) + order(z[idx_s:idx_e], decreasing = TRUE)
  }
  data <- temp_df[sorted_idx, ] # 데이터를 Z 순서대로 뒤섞음
  
  # 정렬된 변수들 다시 뽑아내기
  searched <- data$outside # Outside는 이미 검색(확보)한 것으로 간주 (초기값 1)
  z_sorted <- data$z
  u_post_sorted <- data$u_post
  
  # [검색 행동 시뮬레이션: Searching Logic]
  
  for(i in 1:N_cons) {
    idx_s <- (i-1)*N_prod + 1
    idx_e <- i*N_prod
    
    # 1등(Outside)은 이미 봤으니, 2등부터 순서대로 보면서 고민
    for(j in (idx_s + 1):idx_e) {
      curr_r <- idx_s:(j-1) # 지금까지 내가 본 제품들의 인덱스
      
      # 지금까지 본 것들의 실현 효용(u_post)을 확인
      rel_ut <- u_post_sorted[curr_r] * searched[curr_r] 
      rel_ut <- rel_ut[rel_ut != 0] # 0(안 본 것)은 제거
      
      # 내 손안의 최고값 (max_ut) 계산. 아무것도 없으면 -Inf
      max_ut <- if(length(rel_ut)==0) -Inf else max(rel_ut)
      
      # [Weitzman's Optimal Stop Rule]
      # "다음 제품의 기대값(Z)이 현재 내가 가진 최고값(max_ut)보다 크면 검색해라!"
      if(z_sorted[j] > max_ut) searched[j] <- 1
    }
  }
  
  # [구매 결정: Choice Logic]
  tran <- numeric(N_obs) # 구매 여부(Transaction)를 담을 벡터
  searched_ut <- u_post_sorted * searched # 검색 안 한 제품의 효용은 0 처리
  
  for(i in 1:N_cons) {
    idx_s <- (i-1)*N_prod + 1
    idx_e <- i*N_prod
    A <- searched_ut[idx_s:idx_e]
    A[A == 0] <- -100000 # 검색 안 한 건 절대 선택 안 되게 아주 작은 값 부여
    
    # 검색한 것들 중에서 효용이 제일 높은 제품을 선택 (1 표시)
    tran[idx_s + which.max(A) - 1] <- 1
  }
  
  # [결과 정리 및 반환]
  length_col <- rep(N_prod, N_obs)
  searched_mat <- matrix(searched, nrow=N_prod)
  has_searched <- rep(searched_mat[2, ], each=N_prod) # 하나라도 검색했는지 여부
  last_col <- rep(c(rep(0, N_prod-1), 1), N_cons)     # 소비자별 마지막 행 표시
  
  # 시뮬레이션 결과를 행렬로 묶어서 반환
  sim_data <- cbind(data[, 1:10], last_col, has_searched, length_col, searched, tran)
  return(as.matrix(sim_data))
}


# ==============================================================================
# 3. Kernel Likelihood Function (최적화 버전)
# ==============================================================================

# ------------------------------------------------------------------------------
# Wrapper Function (liklWeitz_kernel_1)
# ------------------------------------------------------------------------------
liklWeitz_kernel_1 <- function(param, data, D, scaling, seed, z_method) {
  set.seed(seed)
  N_obs <- nrow(data)
  nalt <- 5
  
  epsilonDraw <- matrix(rnorm(N_obs * D), nrow = N_obs, ncol = D)
  muDraw <- matrix(rnorm(N_obs * D), nrow = N_obs, ncol = D)
  
  val <- liklWeitz_kernel_2(param, data, D, scaling, nalt, epsilonDraw, muDraw, z_method)
  return(val)
}

# ------------------------------------------------------------------------------
# Core Likelihood Function (liklWeitz_kernel_2) - 최적화 버전
# ------------------------------------------------------------------------------
liklWeitz_kernel_2 <- function(param, dat, D, scaling, nalt, epsilonDraw, muDraw, z_method) {
  
  # [1] Scaling 파라미터
  scaling_order  <- scaling[1]
  scaling_keep   <- scaling[2]
  scaling_stop   <- scaling[3]
  scaling_choice <- scaling[4]
  
  # [2] 데이터 파싱
  nc <- ncol(dat)
  consumer <- dat[, 1]
  N_obs <- nrow(dat)
  N_cons <- length(unique(consumer))
  
  tran <- dat[, nc]
  searched <- dat[, nc - 1]
  last <- dat[, nc - 4]
  has_searched <- dat[, nc - 3]
  outside <- dat[, 3]
  
  # [3] 파라미터 및 효용 계산
  c_val <- exp(param[length(param)])
  X <- dat[, 4:(3 + length(param) - 1)]
  xi <- as.vector(as.matrix(X) %*% param[1:(length(param) - 1)])
  
  delta <- (matrix(xi, nrow = N_obs, ncol = D) + muDraw) * (1 - outside)
  u_post <- delta + epsilonDraw
  
  # [4] Z값 계산
  c_vec <- rep(c_val, N_obs)
  z <- get_z_values(c_vec, delta, z_method)
  
  # [5] 검색 안 한 제품은 NA 처리
  ut_searched <- u_post
  searched_expanded <- matrix(searched, nrow = N_obs, ncol = D)
  ut_searched[searched_expanded == 0] <- NA
  
  # [6] Wide Format 변환
  ut_wide <- matrix(ut_searched, nrow = nalt, ncol = N_cons * D)
  z_wide <- matrix(z, nrow = nalt, ncol = N_cons * D)
  
  # ============================================================================
  # [7] 최적화: Ymax 계산 (matrixStats 패키지 활용)
  # ============================================================================
  
  
  # Step 1: NA를 -Inf로 일괄 변환 
  ut_wide[is.na(ut_wide)] <- -Inf
  
  # Step 2: matrixStats의 colCummaxs 사용 (Loop 제거)
  ymax_wide <- colCummaxs(ut_wide)
  
  # Step 3: Shift down
  ymax_shifted <- rbind(rep(-99999, ncol(ymax_wide)), ymax_wide[1:(nalt-1), ])
  ymax <- matrix(ymax_shifted, nrow = N_obs, ncol = D)
  
  # ============================================================================
  # [8] Zmax 계산 (Index Reordering + colCummaxs)
  # ============================================================================
  # 인덱싱으로 뒤집어서 계산.
  
  # Step 1: 행 순서 뒤집기 (Vectorized)
  z_rev <- z_wide[nalt:1, ]
  
  # Step 2: colCummaxs 적용
  zmax_rev <- colCummaxs(z_rev)
  
  # Step 3: 다시 원상복구 및 Shift
  zmax_wide <- zmax_rev[nalt:1, ]
  zmax_shifted <- rbind(zmax_wide[2:nalt, ], rep(-99999, ncol(zmax_wide)))
  zmax <- matrix(zmax_shifted, nrow = N_obs, ncol = D)
  
  # ============================================================================
  # [9] u0 계산 (Outside Option Value)
  # ============================================================================
  u0_vals <- u_post * outside
  u0_wide <- matrix(u0_vals, nrow = nalt, ncol = N_cons * D)
  u0_sum <- colSums(u0_wide)
  u0_replicated <- matrix(rep(u0_sum, each = nalt), nrow = nalt, ncol = N_cons * D)
  u0 <- matrix(u0_replicated, nrow = N_obs, ncol = D)
  
  # ============================================================================
  # [10] Calculate Rules - 벡터화된 마스킹
  # ============================================================================
  mask_order  <- has_searched * searched * (1 - outside) * (1 - last)
  mask_keep   <- has_searched * searched * (1 - outside)
  mask_stop   <- has_searched * (1 - searched)
  mask_start  <- (1 - has_searched) * (1 - outside)
  mask_choice <- (1 - tran) * searched
  
  # --- Rule 1: Order Rule ---
  term_order <- exp(scaling_order * (z - zmax))
  term_order[mask_order == 0, ] <- 0
  
  # --- Rule 2: Stopping Rule (3가지 케이스) ---
  term_keep <- exp(scaling_keep * (z - ymax))
  term_keep[mask_keep == 0, ] <- 0
  
  term_stop <- exp(scaling_stop * (ymax - z))
  term_stop[mask_stop == 0, ] <- 0
  
  term_start <- exp(scaling_stop * (u0 - z))
  term_start[mask_start == 0, ] <- 0
  
  denom_search <- term_keep + term_stop + term_start
  
  # --- Rule 3: Choice Rule ---
  uch_vals <- u_post * tran
  uch_wide <- matrix(uch_vals, nrow = nalt, ncol = N_cons * D)
  uch_sum <- colSums(uch_wide)
  u_ch_max <- matrix(rep(uch_sum, each = nalt), nrow = N_obs, ncol = D)
  
  term_choice <- exp(scaling_choice * (u_ch_max - u_post))
  term_choice[mask_choice == 0, ] <- 0
  
  # ============================================================================
  # [11] 최적화: rowsum 
  # ============================================================================
  denom <- term_order + denom_search + term_choice
  denom_by_consumer <- rowsum(denom, consumer)
  
  # 수치 안정성
  denom_by_consumer[denom_by_consumer > 0 & denom_by_consumer < 2.2205e-16] <- 2.2205e-16
  denom_by_consumer[denom_by_consumer > 1e+20] <- 1e+20
  
  # ============================================================================
  # [12] 확률 계산 및 로그우도
  # ============================================================================
  prob_matrix <- 1 / (1 + denom_by_consumer)
  llk_per_consumer <- rowMeans(prob_matrix)
  llk_per_consumer[llk_per_consumer < 1e-100] <- 1e-100
  
  total_ll <- -sum(log(llk_per_consumer))
  
  return(total_ll)
}
# ------------------------------------------------------------------------------
# 4. MAIN EXECUTION LOOP (실행 루프)
# ------------------------------------------------------------------------------
# 화면에 로그를 출력하며 실행 상태를 보여줍니다.
cat("==============================================================\n")
cat(" Running Weitzman Model (Paper Notation Corrected)\n")
cat(" Method:", METHOD_TO_USE, "\n")
cat(" Scaling:", SCALING_VEC, "\n")
cat("==============================================================\n")

results_list <- list() # 결과를 저장할 리스트
total_start_time <- Sys.time() # 전체 시작 시간 기록

for (S in 1:S_ITER) { # Seed 1번부터 5번까지 반복 실험
  iter_start_time <- Sys.time()
  cat(sprintf("\n[Seed %d / %d] Simulating & Estimating (%s)... ", S, S_ITER, METHOD_TO_USE))
  
  # [1. 데이터 생성] 가상의 소비자들이 쇼핑한 데이터를 만듭니다.
  sim_data <- simWeitz_R(N_CONS, N_PROD, TRUE_PARAM, seed = S, z_method = METHOD_TO_USE)
  
  # [2. 파라미터 추정] 만들어진 데이터만 보고 원래 파라미터(TRUE_PARAM)를 역추적합니다.
  # 초기값 설정: [0, 0, 0, 0, -2] (Cost는 exp(-2) = 0.13 정도에서 시작)
  param0 <- c(0, 0, 0, 0, -2) 
  
  # tryCatch를 사용하여 에러가 발생해도 멈추지 않고 다음 Seed로 넘어가게 함
  est_res <- tryCatch({
    optim(
      par = param0,            # 시작점
      fn = liklWeitz_kernel_1, # 목표 함수 (Likelihood)
      method = "BFGS",         # 최적화 알고리즘 (기울기 기반)
      data = sim_data,         # 데이터
      D = D_DRAWS,             # 시뮬레이션 횟수
      scaling = SCALING_VEC,   # 스케일링 벡터
      seed = S,                # 시드
      z_method = METHOD_TO_USE,# Z 계산 방식
      control = list(fnscale = 1, maxit = 1000) # 최대 1000번 반복
    )
  }, error = function(e) {
    cat("\n   !!! Error in Seed", S, ":", e$message, "\n")
    return(NULL) # 실패 시 NULL 반환
  })
  
  iter_end_time <- Sys.time()
  iter_duration <- round(as.numeric(iter_end_time - iter_start_time, units="secs"), 2)
  
  if(!is.null(est_res)) {
    # 성공 시: 결과 출력 및 저장
    cat(sprintf("Done in %.2f sec.\n", iter_duration))
    cat("   NegLL:", round(est_res$value, 4), "| Conv:", est_res$convergence, "\n")
    cat("   Est:", round(est_res$par, 4), "\n")
    results_list[[S]] <- c(est_res$par, est_res$value, est_res$convergence)
  } else {
    # 실패 시: NA 저장
    cat(sprintf("Failed after %.2f sec.\n", iter_duration))
    results_list[[S]] <- rep(NA, 7)
  }
}

total_end_time <- Sys.time()
total_duration <- as.numeric(total_end_time - total_start_time, units="mins")
cat(sprintf("\n All Done! Total Execution Time: %.2f minutes\n", total_duration))

# ------------------------------------------------------------------------------
# 5. RESULTS (결과 종합 및 저장)
# ------------------------------------------------------------------------------
# 리스트에 담긴 결과들을 하나의 표(Matrix -> DataFrame)로 합칩니다.
final_res <- do.call(rbind, results_list)
colnames(final_res) <- c("Beta1","Beta2","Beta3","Beta4","LogC","NegLL","Conv")
res_df <- as.data.frame(final_res)

# 평균값 출력 (5번 실험의 평균)
cat("\n\n================ FINAL RESULTS (Average) ================\n")
print(colMeans(res_df, na.rm=TRUE))
cat("True Params:", TRUE_PARAM, "\n") # 정답과 비교

# CSV 파일로 저장
filename <- paste0("Results_Weitz_Kernel_", METHOD_TO_USE, "_NotationCorrected.csv")
write.csv(res_df, filename, row.names = FALSE)
cat("Saved to:", filename, "\n")
