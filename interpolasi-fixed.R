# 1. tabel beda hingga (newton maju/mundur, gauss, stirling)
buat_tabel_beda <- function(x, y) {
  n <- length(x)
  mat <- matrix(NA, nrow = n, ncol = n + 1)
  mat[, 1] <- x
  mat[, 2] <- y
  for (j in 3:(n + 1)) {
    for (i in 1:(n - j + 2)) {
      mat[i, j] <- mat[i + 1, j - 1] - mat[i, j - 1]
    }
  }
  df <- as.data.frame(mat)
  colnames(df) <- c("x", "y", paste0("d^", 1:(n - 1), "y"))
  return(df)
}

# tabel beda terbagi (newton umum)
buat_tabel_beda_terbagi <- function(x, y) {
  n <- length(x)
  mat <- matrix(NA, nrow = n, ncol = n + 1)
  mat[, 1] <- x
  mat[, 2] <- y
  for (j in 3:(n + 1)) {
    for (i in 1:(n - j + 2)) {
      mat[i, j] <- (mat[i + 1, j - 1] - mat[i, j - 1]) / (x[i + j - 2] - x[i])
    }
  }
  df <- as.data.frame(mat)
  colnames(df) <- c("x", "y", paste0("DD_", 1:(n - 1)))
  return(df)
}

# 3. metode interpolasi
newton_maju <- function(x, y, x_eval, tab) {
  n <- length(x); h <- x[2] - x[1]; p <- (x_eval - x[1]) / h
  hasil <- y[1]; p_prod <- 1; fakt <- 1
  for (k in 1:(n - 1)) {
    p_prod <- p_prod * (p - (k - 1)); fakt <- fakt * k
    hasil <- hasil + (p_prod / fakt) * tab[1, k + 2]
  }
  return(list(param = sprintf("p = %.4f (x0 = %g)", p, x[1]), nilai = hasil))
}

newton_mundur <- function(x, y, x_eval, tab) {
  n <- length(x); h <- x[2] - x[1]; s <- (x_eval - x[n]) / h
  hasil <- y[n]; s_prod <- 1; fakt <- 1
  for (k in 1:(n - 1)) {
    s_prod <- s_prod * (s + (k - 1)); fakt <- fakt * k
    hasil <- hasil + (s_prod / fakt) * tab[n - k, k + 2]
  }
  return(list(param = sprintf("s = %.4f (xn = %g)", s, x[n]), nilai = hasil))
}

newton_umum <- function(x, y, x_eval, tab_dd) {
  n <- length(x)
  hasil <- y[1]; x_prod <- 1
  for (k in 1:(n - 1)) {
    x_prod <- x_prod * (x_eval - x[k])
    hasil <- hasil + tab_dd[1, k + 2] * x_prod
  }
  return(list(param = "Beda Terbagi", nilai = hasil))
}

lagrange_interp <- function(x, y, x_eval) {
  n <- length(x); hasil <- 0
  for (i in 1:n) {
    Li <- 1
    for (j in 1:n) if (i != j) Li <- Li * (x_eval - x[j]) / (x[i] - x[j])
    hasil <- hasil + Li * y[i]
  }
  return(list(param = "Bobot Li(x)", nilai = hasil))
}

gauss_maju <- function(x, y, x_eval, tab) {
  n <- length(x); h <- x[2] - x[1]; mid <- ceiling(n / 2)
  p <- (x_eval - x[mid]) / h
  hasil <- y[mid]
  if (n >= 2) hasil <- hasil + p * tab[mid, 3]
  if (n >= 3) hasil <- hasil + (p * (p - 1) / factorial(2)) * tab[mid - 1, 4]
  if (n >= 4) hasil <- hasil + ((p + 1) * p * (p - 1) / factorial(3)) * tab[mid - 1, 5]
  if (n >= 5) hasil <- hasil + ((p + 1) * p * (p - 1) * (p - 2) / factorial(4)) * tab[mid - 2, 6]
  return(list(param = sprintf("p = %.4f (x0 = %g)", p, x[mid]), nilai = hasil))
}

gauss_mundur <- function(x, y, x_eval, tab) {
  n <- length(x); h <- x[2] - x[1]; mid <- ceiling(n / 2)
  p <- (x_eval - x[mid]) / h
  hasil <- y[mid]
  if (n >= 2) hasil <- hasil + p * tab[mid - 1, 3]
  if (n >= 3) hasil <- hasil + ((p + 1) * p / factorial(2)) * tab[mid - 1, 4]
  if (n >= 4) hasil <- hasil + ((p + 1) * p * (p - 1) / factorial(3)) * tab[mid - 2, 5]
  if (n >= 5) hasil <- hasil + ((p + 2) * (p + 1) * p * (p - 1) / factorial(4)) * tab[mid - 2, 6]
  return(list(param = sprintf("p = %.4f (x0 = %g)", p, x[mid]), nilai = hasil))
}

stirling_delta <- function(x, y, x_eval, tab) {
  n <- length(x); h <- x[2] - x[1]; mid <- ceiling(n / 2)
  p <- (x_eval - x[mid]) / h
  hasil <- y[mid]
  if (n >= 2) hasil <- hasil + p * ((tab[mid - 1, 3] + tab[mid, 3]) / 2)
  if (n >= 3) hasil <- hasil + (p^2 / factorial(2)) * tab[mid - 1, 4]
  if (n >= 4) hasil <- hasil + ((p * (p^2 - 1)) / factorial(3)) * ((tab[mid - 2, 5] + tab[mid - 1, 5]) / 2)
  if (n >= 5) hasil <- hasil + ((p^2 * (p^2 - 1)) / factorial(4)) * tab[mid - 2, 6]
  return(list(param = sprintf("p = %.4f (x0 = %g)", p, x[mid]), nilai = hasil))
}

# input data
cat("Metode Interpolasi\n")
n <- as.integer(readline(prompt = "Masukkan jumlah data (n): "))

x <- numeric(n)
y <- numeric(n)

cat("\nInput nilai x:\n")
for (i in 1:n) {
  x[i] <- as.numeric(readline(prompt = paste0("Masukkan x[", i - 1, "]: ")))
}

cat("\nInput nilai y:\n")
for (i in 1:n) {
  y[i] <- as.numeric(readline(prompt = paste0("Masukkan y[", i - 1, "]: ")))
}

# tampilan tabel beda
tab_beda <- buat_tabel_beda(x, y)
tab_dd   <- buat_tabel_beda_terbagi(x, y)

cat("\nTabel Beda Hingga\n")
print(tab_beda)

cat("\nTabel Beda Terbagi\n")
print(tab_dd)

# evaluasi x
repeat {
  inp <- readline(prompt = "\nMasukkan titik x (ketik 'q' untuk keluar): ")
  if (tolower(trimws(inp)) == "q") {
    cat("Selesai.\n")
    break
  }
  
  x_eval <- suppressWarnings(as.numeric(inp))
  if (is.na(x_eval)) {
    cat("Input tidak valid! Masukkan angka atau 'q' untuk keluar.\n")
    next
  }
  
  r_nm <- newton_maju(x, y, x_eval, tab_beda)
  r_nb <- newton_mundur(x, y, x_eval, tab_beda)
  r_nu <- newton_umum(x, y, x_eval, tab_dd)
  r_lg <- lagrange_interp(x, y, x_eval)
  r_gm <- gauss_maju(x, y, x_eval, tab_beda)
  r_gb <- gauss_mundur(x, y, x_eval, tab_beda)
  r_st <- stirling_delta(x, y, x_eval, tab_beda)
  
  rekap <- data.frame(
    Metode = c(
      "Interpolasi Newton Maju",
      "Interpolasi Newton Mundur",
      "Interpolasi Newton Umum",
      "Interpolasi Lagrange",
      "Interpolasi Gauss Maju",
      "Interpolasi Gauss Mundur",
      "Interpolasi Stirling"
    ),
    Parameter = c(
      r_nm$param, r_nb$param, r_nu$param, r_lg$param,
      r_gm$param, r_gb$param, r_st$param
    ),
    Hasil = sprintf("%.6f", c(
      r_nm$nilai, r_nb$nilai, r_nu$nilai, r_lg$nilai,
      r_gm$nilai, r_gb$nilai, r_st$nilai
    ))
  )
  
  cat(sprintf("\nRekap hasil interpolasi pada x = %g ===\n", x_eval))
  print(rekap, row.names = FALSE, right = FALSE)
}