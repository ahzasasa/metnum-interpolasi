# fungsi tabel beda hingga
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

# fungsi interpolasi stirling
stirling_delta <- function(x, y, x_eval) {
  n <- length(x)
  h <- x[2] - x[1]
  mid <- ceiling(n / 2)
  p <- (x_eval - x[mid]) / h
  tab <- buat_tabel_beda(x, y)
  
  y0 <- y[mid]
  hasil <- y0
  
  # suku 1
  if (mid - 1 >= 1 && ncol(tab) >= 3 && !is.na(tab[mid, 3])) {
    d1_m <- tab[mid - 1, 3]
    d1_0 <- tab[mid, 3]
    hasil <- hasil + p * ((d1_m + d1_0) / 2)
  }
  # suku 2
  if (mid - 1 >= 1 && ncol(tab) >= 4 && !is.na(tab[mid - 1, 4])) {
    d2_m <- tab[mid - 1, 4]
    hasil <- hasil + (p^2 / factorial(2)) * d2_m
  }
  # suku 3
  if (mid - 2 >= 1 && ncol(tab) >= 5 && !is.na(tab[mid - 1, 5])) {
    d3_m2 <- tab[mid - 2, 5]
    d3_m1 <- tab[mid - 1, 5]
    hasil <- hasil + ((p * (p^2 - 1)) / factorial(3)) * ((d3_m2 + d3_m1) / 2)
  }
  # suku 4
  if (mid - 2 >= 1 && ncol(tab) >= 6 && !is.na(tab[mid - 2, 6])) {
    d4_m2 <- tab[mid - 2, 6]
    hasil <- hasil + ((p^2 * (p^2 - 1)) / factorial(4)) * d4_m2
  }
  
  return(list(x0 = x[mid], h = h, p = p, nilai = hasil))
}

# input data
cat("Interpolasi Striling\n")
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

# tabel beda hingga
tab <- buat_tabel_beda(x, y)
cat("\nTabel beda hingga:\n")
print(tab)

# evaluasi titik x
repeat {
  inp <- readline(prompt = "\nMasukkan titik x evaluasi (ketik 'q' untuk keluar): ")
  
  if (tolower(trimws(inp)) == "q") {
    cat("Selesai.\n")
    break
  }
  
  x_eval <- suppressWarnings(as.numeric(inp))
  if (is.na(x_eval)) {
    cat("Input tidak valid! Masukkan angka atau 'q' untuk keluar.\n")
    next
  }
  
  res <- stirling_delta(x, y, x_eval)
  
  cat("\nParameter dan hasil:\n")
  cat(sprintf("Titik pusat (x0) = %g | h = %g | p = %.4f\n", res$x0, res$h, res$p))
  cat(sprintf("y(%.2f) = %.6f\n", x_eval, res$nilai))
}