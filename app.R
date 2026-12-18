library(shiny)
library(bslib)
library(rhandsontable)
library(DT)
library(ggplot2)
library(openxlsx)

# ==============================================================================
# FUNGSI-FUNGSI NUMERIK (INTERPOLASI & DIFERENSIASI)
# ==============================================================================

# 1. Membuat Tabel Beda Hingga (Forward Difference Table)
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

# 2. Membuat Tabel Beda Terbagi (Divided Difference Table)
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

# 3. Interpolasi Newton Maju
calc_newton_maju <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  p <- (x_eval - x[1]) / h
  tab <- buat_tabel_beda(x, y)
  
  hasil <- y[1]
  langkah <- c(paste0("Parameter: x0 = ", x[1], ", h = ", h, ", p = (x - x0)/h = ", round(p, dec)))
  langkah <- c(langkah, paste0("Suku 0: f(x0) = ", round(y[1], dec)))
  
  fakt <- 1
  p_prod <- 1
  for (k in 1:(n - 1)) {
    p_prod <- p_prod * (p - (k - 1))
    fakt <- fakt * k
    delta_y <- tab[1, k + 2]
    suku <- (p_prod / fakt) * delta_y
    hasil <- hasil + suku
    langkah <- c(langkah, sprintf("Suku %d: [p_prod / %d!] * d^%dy0 = [%.6f / %d] * %.6f = %.*f",
                                  k, k, k, p_prod, fakt, delta_y, dec, suku))
  }
  list(nilai = hasil, p = p, h = h, x0 = x[1], langkah = langkah, tabel = tab)
}

# 4. Interpolasi Newton Mundur
calc_newton_mundur <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  p <- (x_eval - x[n]) / h
  tab <- buat_tabel_beda(x, y)
  
  hasil <- y[n]
  langkah <- c(paste0("Parameter: xn = ", x[n], ", h = ", h, ", s = (x - xn)/h = ", round(p, dec)))
  langkah <- c(langkah, paste0("Suku 0: f(xn) = ", round(y[n], dec)))
  
  fakt <- 1
  p_prod <- 1
  for (k in 1:(n - 1)) {
    p_prod <- p_prod * (p + (k - 1))
    fakt <- fakt * k
    nabla_y <- tab[n - k, k + 2]
    suku <- (p_prod / fakt) * nabla_y
    hasil <- hasil + suku
    langkah <- c(langkah, sprintf("Suku %d: [s_prod / %d!] * nabla^%dyn = [%.6f / %d] * %.6f = %.*f",
                                  k, k, k, p_prod, fakt, nabla_y, dec, suku))
  }
  list(nilai = hasil, p = p, h = h, x0 = x[n], langkah = langkah, tabel = tab)
}

# 5. Interpolasi Newton Umum (Divided Difference)
calc_newton_umum <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  tab <- buat_tabel_beda_terbagi(x, y)
  
  hasil <- y[1]
  langkah <- c(paste0("Suku 0: f[x0] = ", round(y[1], dec)))
  x_prod <- 1
  for (k in 1:(n - 1)) {
    x_prod <- x_prod * (x_eval - x[k])
    dd <- tab[1, k + 2]
    suku <- dd * x_prod
    hasil <- hasil + suku
    langkah <- c(langkah, sprintf("Suku %d: f[x0..x%d] * prod(x-xi) = %.6f * %.6f = %.*f",
                                  k, k, dd, x_prod, dec, suku))
  }
  list(nilai = hasil, langkah = langkah, tabel = tab)
}

# 6. Interpolasi Lagrange
calc_lagrange <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  hasil <- 0
  langkah <- c()
  for (i in 1:n) {
    Li <- 1
    for (j in 1:n) {
      if (i != j) {
        Li <- Li * (x_eval - x[j]) / (x[i] - x[j])
      }
    }
    suku <- Li * y[i]
    hasil <- hasil + suku
    langkah <- c(langkah, sprintf("i=%d: L_%d(%.2f) = %.6f  -->  L_%d * y_%d = %.*f",
                                  i - 1, i - 1, x_eval, Li, i - 1, i - 1, dec, suku))
  }
  list(nilai = hasil, langkah = langkah)
}

# 7. Interpolasi Gauss Maju
calc_gauss_maju <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  mid <- ceiling(n / 2) # Untuk n=5, mid=3 (x0 = 1.1)
  p <- (x_eval - x[mid]) / h
  tab <- buat_tabel_beda(x, y)
  
  hasil <- y[mid]
  langkah <- c(paste0("Titik pusat x0 = ", x[mid], " (indeks ", mid, "), h = ", h, ", p = ", round(p, dec)))
  langkah <- c(langkah, paste0("Suku 0: y0 = ", round(y[mid], dec)))
  
  # Suku Gauss Maju untuk n=5 (atau umum)
  if (n >= 2 && mid <= n - 1) {
    s1 <- p * tab[mid, 3]
    hasil <- hasil + s1
    langkah <- c(langkah, sprintf("Suku 1: p * d^1y0 = %.6f * %.6f = %.*f", p, tab[mid, 3], dec, s1))
  }
  if (n >= 3 && mid - 1 >= 1) {
    s2 <- (p * (p - 1) / factorial(2)) * tab[mid - 1, 4]
    hasil <- hasil + s2
    langkah <- c(langkah, sprintf("Suku 2: [p(p-1)/2!] * d^2y-1 = %.6f * %.6f = %.*f", p*(p-1)/2, tab[mid-1, 4], dec, s2))
  }
  if (n >= 4 && mid - 1 >= 1 && !is.na(tab[mid - 1, 5])) {
    s3 <- ((p + 1) * p * (p - 1) / factorial(3)) * tab[mid - 1, 5]
    hasil <- hasil + s3
    langkah <- c(langkah, sprintf("Suku 3: [(p+1)p(p-1)/3!] * d^3y-1 = %.6f * %.6f = %.*f", (p+1)*p*(p-1)/6, tab[mid-1, 5], dec, s3))
  }
  if (n >= 5 && mid - 2 >= 1 && !is.na(tab[mid - 2, 6])) {
    s4 <- ((p + 1) * p * (p - 1) * (p - 2) / factorial(4)) * tab[mid - 2, 6]
    hasil <- hasil + s4
    langkah <- c(langkah, sprintf("Suku 4: [(p+1)p(p-1)(p-2)/4!] * d^4y-2 = %.6f * %.6f = %.*f", (p+1)*p*(p-1)*(p-2)/24, tab[mid-2, 6], dec, s4))
  }
  list(nilai = hasil, p = p, h = h, x0 = x[mid], langkah = langkah, tabel = tab)
}

# 8. Interpolasi Gauss Mundur
calc_gauss_mundur <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  mid <- ceiling(n / 2)
  p <- (x_eval - x[mid]) / h
  tab <- buat_tabel_beda(x, y)
  
  hasil <- y[mid]
  langkah <- c(paste0("Titik pusat x0 = ", x[mid], " (indeks ", mid, "), h = ", h, ", p = ", round(p, dec)))
  langkah <- c(langkah, paste0("Suku 0: y0 = ", round(y[mid], dec)))
  
  if (n >= 2 && mid - 1 >= 1) {
    s1 <- p * tab[mid - 1, 3]
    hasil <- hasil + s1
    langkah <- c(langkah, sprintf("Suku 1: p * d^1y-1 = %.6f * %.6f = %.*f", p, tab[mid-1, 3], dec, s1))
  }
  if (n >= 3 && mid - 1 >= 1) {
    s2 <- ((p + 1) * p / factorial(2)) * tab[mid - 1, 4]
    hasil <- hasil + s2
    langkah <- c(langkah, sprintf("Suku 2: [(p+1)p/2!] * d^2y-1 = %.6f * %.6f = %.*f", (p+1)*p/2, tab[mid-1, 4], dec, s2))
  }
  if (n >= 4 && mid - 2 >= 1 && !is.na(tab[mid - 2, 5])) {
    s3 <- ((p + 1) * p * (p - 1) / factorial(3)) * tab[mid - 2, 5]
    hasil <- hasil + s3
    langkah <- c(langkah, sprintf("Suku 3: [(p+1)p(p-1)/3!] * d^3y-2 = %.6f * %.6f = %.*f", (p+1)*p*(p-1)/6, tab[mid-2, 5], dec, s3))
  }
  if (n >= 5 && mid - 2 >= 1 && !is.na(tab[mid - 2, 6])) {
    s4 <- ((p + 2) * (p + 1) * p * (p - 1) / factorial(4)) * tab[mid - 2, 6]
    hasil <- hasil + s4
    langkah <- c(langkah, sprintf("Suku 4: [(p+2)(p+1)p(p-1)/4!] * d^4y-2 = %.6f * %.6f = %.*f", (p+2)*(p+1)*p*(p-1)/24, tab[mid-2, 6], dec, s4))
  }
  list(nilai = hasil, p = p, h = h, x0 = x[mid], langkah = langkah, tabel = tab)
}

# 9. Interpolasi Stirling (Rata-rata Gauss Maju & Mundur)
calc_stirling <- function(x, y, x_eval, dec = 6) {
  gm <- calc_gauss_maju(x, y, x_eval, dec)
  gb <- calc_gauss_mundur(x, y, x_eval, dec)
  hasil <- (gm$nilai + gb$nilai) / 2
  langkah <- c(
    paste0("Parameter: x0 = ", gm$x0, ", h = ", gm$h, ", p = ", round(gm$p, dec)),
    paste0("Nilai Gauss Maju   = ", round(gm$nilai, dec)),
    paste0("Nilai Gauss Mundur = ", round(gb$nilai, dec)),
    paste0("Stirling = (Gauss Maju + Gauss Mundur) / 2 = ", round(hasil, dec))
  )
  list(nilai = hasil, p = gm$p, h = gm$h, x0 = gm$x0, langkah = langkah, tabel = gm$tabel)
}

# 10. Diferensiasi Numerik: Newton Maju (Turunan 1 & 2, hingga orde d^4)
calc_diff_maju <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  p <- (x_eval - x[1]) / h
  tab <- buat_tabel_beda(x, y)
  
  d1 <- if (n >= 2) tab[1, 3] else 0
  d2 <- if (n >= 3) tab[1, 4] else 0
  d3 <- if (n >= 4) tab[1, 5] else 0
  d4 <- if (n >= 5) tab[1, 6] else 0
  
  # Turunan pertama: dy/dx = (1/h) * [d1 + (2p-1)/2 * d2 + (3p^2-6p+2)/6 * d3 + (4p^3-18p^2+22p-6)/24 * d4]
  y_prime <- (1 / h) * (
    d1 +
      ((2 * p - 1) / 2) * d2 +
      ((3 * p^2 - 6 * p + 2) / 6) * d3 +
      ((4 * p^3 - 18 * p^2 + 22 * p - 6) / 24) * d4
  )
  
  # Turunan kedua: d2y/dx2 = (1/h^2) * [d2 + (p-1) * d3 + (12p^2-36p+22)/24 * d4]
  y_double_prime <- (1 / (h^2)) * (
    d2 +
      (p - 1) * d3 +
      ((12 * p^2 - 36 * p + 22) / 24) * d4
  )
  
  list(y1 = y_prime, y2 = y_double_prime, p = p, h = h, x0 = x[1], d = c(d1, d2, d3, d4))
}

# 11. Diferensiasi Numerik: Newton Mundur (Turunan 1 & 2, hingga orde nabla^4)
calc_diff_mundur <- function(x, y, x_eval, dec = 6) {
  n <- length(x)
  h <- x[2] - x[1]
  s <- (x_eval - x[n]) / h
  tab <- buat_tabel_beda(x, y)
  
  n1 <- if (n >= 2) tab[n - 1, 3] else 0
  n2 <- if (n >= 3) tab[n - 2, 4] else 0
  n3 <- if (n >= 4) tab[n - 3, 5] else 0
  n4 <- if (n >= 5) tab[n - 4, 6] else 0
  
  # Turunan pertama
  y_prime <- (1 / h) * (
    n1 +
      ((2 * s + 1) / 2) * n2 +
      ((3 * s^2 + 6 * s + 2) / 6) * n3 +
      ((4 * s^3 + 18 * s^2 + 22 * s + 6) / 24) * n4
  )
  
  # Turunan kedua
  y_double_prime <- (1 / (h^2)) * (
    n2 +
      (s + 1) * n3 +
      ((12 * s^2 + 36 * s + 22) / 24) * n4
  )
  
  list(y1 = y_prime, y2 = y_double_prime, p = s, h = h, x0 = x[n], d = c(n1, n2, n3, n4))
}


# ==============================================================================
# USER INTERFACE (UI) ALA SPSS DENGAN BSLIB
# ==============================================================================
ui <- page_sidebar(
  title = "Interpolasi & Diferensiasi Numerik",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#2b5c8f"),
  
  sidebar = sidebar(
    width = 340,
    title = "Panel Kontrol & Data",
    
    # Preset & Input Tabel
    actionButton("load_preset", "Muat Data Tugas (5 Titik)", icon = icon("database"), class = "btn-outline-primary btn-sm w-100 mb-2"),
    p(strong("Input Data (Klik sel untuk edit):"), class = "mb-1 small"),
    rHandsontableOutput("data_table"),
    hr(class = "my-2"),
    
    # Titik Evaluasi & Pengaturan
    numericInput("x_eval", "Titik Evaluasi (x):", value = 0.5, step = 0.1),
    selectInput("metode_interp", "Pilih Metode Interpolasi:",
                choices = c("Newton Maju" = "nmaju",
                            "Newton Mundur" = "nmundur",
                            "Newton Umum (Divided Diff)" = "numum",
                            "Lagrange" = "lagrange",
                            "Gauss Maju" = "gmaju",
                            "Gauss Mundur" = "gmundur",
                            "Stirling" = "stirling")),
    sliderInput("desimal", "Presisi Desimal:", min = 2, max = 10, value = 6, step = 1),
    textInput("fungsi_eksak", "Fungsi Eksak Opsional (mis: exp(x)):", value = "exp(x)"),
    hr(class = "my-2"),
    downloadButton("export_excel", "Export Output ke Excel (.xlsx)", class = "btn-success w-100")
  ),
  
  # Main Output Viewer ala SPSS
  navset_card_underline(
    id = "main_tabs",
    
    nav_panel("1. Detail Perhitungan Interpolasi",
              uiOutput("validasi_h"),
              layout_columns(
                col_widths = c(7, 5),
                card(
                  card_header("Tabel Beda Hingga / Beda Terbagi"),
                  DTOutput("tbl_beda")
                ),
                card(
                  card_header("Ringkasan Hasil Interpolasi"),
                  verbatimTextOutput("hasil_ringkas")
                )
              ),
              card(
                card_header("Penjabaran Langkah Perhitungan Lengkap"),
                verbatimTextOutput("langkah_interp")
              )
    ),
    
    nav_panel("2. Diferensiasi Numerik",
              layout_columns(
                col_widths = c(6, 6),
                card(
                  card_header("Newton Maju — y'(x) & y''(x)"),
                  verbatimTextOutput("out_diff_maju")
                ),
                card(
                  card_header("Newton Mundur — y'(x) & y''(x)"),
                  verbatimTextOutput("out_diff_mundur")
                )
              ),
              card(
                card_header("Tabel Perbandingan Diferensiasi Numerik"),
                DTOutput("tbl_diff_comp")
              )
    ),
    
    nav_panel("3. Perbandingan Semua Metode",
              card(
                card_header("Komparasi Hasil Interpolasi Seluruh Metode"),
                DTOutput("tbl_comp_all")
              ),
              card(
                card_header("Catatan Analisis Otomatis"),
                uiOutput("analisis_otomatis")
              )
    ),
    
    nav_panel("4. Visualisasi Kurva",
              card(
                card_header("Grafik Polinom Interpolasi & Garis Singgung Turunan"),
                plotOutput("plot_interp", height = "480px")
              )
    )
  )
)


# ==============================================================================
# SERVER LOGIC
# ==============================================================================
server <- function(input, output, session) {
  
  # Data Awal (Sesuai Tugas Proyek)
  default_data <- data.frame(
    x = c(0.1, 0.6, 1.1, 1.6, 2.1),
    y = c(1.1052, 1.8221, 3.0042, 4.9530, 8.1662)
  )
  
  vals <- reactiveValues(df = default_data)
  
  observeEvent(input$load_preset, {
    vals$df <- default_data
  })
  
  output$data_table <- renderRHandsontable({
    rhandsontable(vals$df, stretchH = "all", rowHeaders = TRUE, height = 175) %>%
      hot_col("x", format = "0.0000") %>%
      hot_col("y", format = "0.0000")
  })
  
  observe({
    if (!is.null(input$data_table)) {
      df_new <- hot_to_r(input$data_table)
      df_new <- df_new[!is.na(df_new$x) & !is.na(df_new$y), ]
      if (nrow(df_new) >= 2) {
        vals$df <- df_new[order(df_new$x), ]
      }
    }
  })
  
  # Cek apakah jarak h seragam
  cek_h <- reactive({
    x <- vals$df$x
    if (length(x) < 2) return(list(uniform = FALSE, h = NA))
    diffs <- round(diff(x), 8)
    list(uniform = length(unique(diffs)) == 1, h = diffs[1])
  })
  
  output$validasi_h <- renderUI({
    info <- cek_h()
    if (!info$uniform && input$metode_interp %in% c("nmaju", "nmundur", "gmaju", "gmundur", "stirling")) {
      div(class = "alert alert-warning mb-2 py-2",
          strong("Peringatan: "), "Jarak antar x tidak seragam! Metode beda hingga mungkin tidak akurat. Disarankan memilih Newton Umum atau Lagrange.")
    } else {
      div(class = "alert alert-info mb-2 py-2",
          strong("Status Data: "), sprintf("Jumlah titik = %d | Derajat Polinom = %d | Jarak h = %s",
                                           nrow(vals$df), nrow(vals$df) - 1, ifelse(info$uniform, info$h, "Tidak Seragam")))
    }
  })
  
  # Evaluasi Nilai Eksak (jika diisi)
  eval_eksak <- function(x_val) {
    if (is.null(input$fungsi_eksak) || trimws(input$fungsi_eksak) == "") return(NA)
    tryCatch(eval(parse(text = input$fungsi_eksak), envir = list(x = x_val)), error = function(e) NA)
  }
  
  # Hitung Metode Terpilih
  hasil_terpilih <- reactive({
    x <- vals$df$x
    y <- vals$df$y
    xv <- input$x_eval
    dec <- input$desimal
    
    switch(input$metode_interp,
           "nmaju"    = calc_newton_maju(x, y, xv, dec),
           "nmundur"  = calc_newton_mundur(x, y, xv, dec),
           "numum"    = calc_newton_umum(x, y, xv, dec),
           "lagrange" = calc_lagrange(x, y, xv, dec),
           "gmaju"    = calc_gauss_maju(x, y, xv, dec),
           "gmundur"  = calc_gauss_mundur(x, y, xv, dec),
           "stirling" = calc_stirling(x, y, xv, dec))
  })
  
  output$tbl_beda <- renderDT({
    res <- hasil_terpilih()
    tab <- if (!is.null(res$tabel)) res$tabel else buat_tabel_beda(vals$df$x, vals$df$y)
    datatable(round(tab, input$desimal), options = list(dom = 't', scrollX = TRUE), rownames = FALSE)
  })
  
  output$hasil_ringkas <- renderText({
    res <- hasil_terpilih()
    eks <- eval_eksak(input$x_eval)
    txt <- sprintf("Titik Evaluasi (x) : %g\nHasil Interpolasi  : %.*f",
                   input$x_eval, input$desimal, res$nilai)
    if (!is.na(eks)) {
      galat <- abs(eks - res$nilai)
      galat_rel <- (galat / abs(eks)) * 100
      txt <- paste0(txt, sprintf("\nNilai Eksak        : %.*f\nGalat Mutlak       : %.*f\nGalat Relatif (%%)  : %.4f%%",
                                 input$desimal, eks, input$desimal, galat, galat_rel))
    }
    txt
  })
  
  output$langkah_interp <- renderText({
    paste(hasil_terpilih()$langkah, collapse = "\n")
  })
  
  # Tab 2: Diferensiasi Numerik
  diff_maju_res <- reactive({ calc_diff_maju(vals$df$x, vals$df$y, input$x_eval, input$desimal) })
  diff_mundur_res <- reactive({ calc_diff_mundur(vals$df$x, vals$df$y, input$x_eval, input$desimal) })
  
  output$out_diff_maju <- renderText({
    r <- diff_maju_res()
    sprintf("Parameter:\n x0 = %g | h = %g | p = %.*f\n\nHasil Turunan:\n y'(%.2f)  = %.*f\n y''(%.2f) = %.*f",
            r$x0, r$h, input$desimal, r$p,
            input$x_eval, input$desimal, r$y1,
            input$x_eval, input$desimal, r$y2)
  })
  
  output$out_diff_mundur <- renderText({
    r <- diff_mundur_res()
    sprintf("Parameter:\n xn = %g | h = %g | s = %.*f\n\nHasil Turunan:\n y'(%.2f)  = %.*f\n y''(%.2f) = %.*f",
            r$x0, r$h, input$desimal, r$p,
            input$x_eval, input$desimal, r$y1,
            input$x_eval, input$desimal, r$y2)
  })
  
  output$tbl_diff_comp <- renderDT({
    rm <- diff_maju_res()
    rb <- diff_mundur_res()
    dec <- input$desimal
    df <- data.frame(
      Metode = c("Newton Maju", "Newton Mundur"),
      Turunan_Pertama = round(c(rm$y1, rb$y1), dec),
      Turunan_Kedua = round(c(rm$y2, rb$y2), dec),
      Selisih_y1 = round(c(0, abs(rm$y1 - rb$y1)), dec),
      Selisih_y2 = round(c(0, abs(rm$y2 - rb$y2)), dec)
    )
    datatable(df, options = list(dom = 't'), rownames = FALSE)
  })
  
  # Tab 3: Perbandingan Semua Metode
  comp_all_df <- reactive({
    x <- vals$df$x
    y <- vals$df$y
    xv <- input$x_eval
    dec <- input$desimal
    eks <- eval_eksak(xv)
    
    metode_list <- list(
      "Newton Maju"   = calc_newton_maju(x, y, xv, dec)$nilai,
      "Newton Mundur" = calc_newton_mundur(x, y, xv, dec)$nilai,
      "Newton Umum"   = calc_newton_umum(x, y, xv, dec)$nilai,
      "Lagrange"      = calc_lagrange(x, y, xv, dec)$nilai,
      "Gauss Maju"    = calc_gauss_maju(x, y, xv, dec)$nilai,
      "Gauss Mundur"  = calc_gauss_mundur(x, y, xv, dec)$nilai,
      "Stirling"      = calc_stirling(x, y, xv, dec)$nilai
    )
    
    nilai_vec <- unlist(metode_list)
    df <- data.frame(
      Metode = names(metode_list),
      Hasil_Interpolasi = round(nilai_vec, dec),
      Galat_Eksak = if (!is.na(eks)) round(abs(eks - nilai_vec), dec) else NA
    )
    df
  })
  
  output$tbl_comp_all <- renderDT({
    datatable(comp_all_df(), options = list(dom = 't'), rownames = FALSE)
  })
  
  output$analisis_otomatis <- renderUI({
    df <- comp_all_df()
    rentang <- max(df$Hasil_Interpolasi) - min(df$Hasil_Interpolasi)
    p(sprintf("Dengan %d titik data yang sama, polinom interpolasi yang terbentuk memiliki derajat %d. Selisih terbesar antar metode pada %d desimal adalah %.*f. Seluruh metode menghasilkan nilai yang sama secara teoritis, dan perbedaan sangat kecil (bila ada) disebabkan oleh pembulatan numerik.",
              nrow(vals$df), nrow(vals$df) - 1, input$desimal, input$desimal, rentang))
  })
  
  # Tab 4: Plot Interaktif
  output$plot_interp <- renderPlot({
    x <- vals$df$x
    y <- vals$df$y
    xv <- input$x_eval
    yv <- hasil_terpilih()$nilai
    slope <- diff_maju_res()$y1
    
    x_grid <- seq(min(x), max(x), length.out = 200)
    y_grid <- sapply(x_grid, function(xi) calc_lagrange(x, y, xi, 6)$nilai)
    df_curve <- data.frame(x = x_grid, y = y_grid)
    
    # Garis singgung di titik evaluasi
    x_tan <- seq(max(min(x), xv - 0.35), min(max(x), xv + 0.35), length.out = 50)
    y_tan <- yv + slope * (x_tan - xv)
    df_tan <- data.frame(x = x_tan, y = y_tan)
    
    ggplot() +
      geom_line(data = df_curve, aes(x = x, y = y), color = "#2b5c8f", linewidth = 1.1) +
      geom_line(data = df_tan, aes(x = x, y = y), color = "#d9534f", linetype = "dashed", linewidth = 0.9) +
      geom_point(data = vals$df, aes(x = x, y = y), color = "black", size = 3) +
      geom_point(aes(x = xv, y = yv), color = "#d9534f", size = 4, shape = 17) +
      labs(
        title = sprintf("Polinom Interpolasi Derajat %d & Garis Singgung di x = %g", nrow(vals$df) - 1, xv),
        subtitle = "Garis biru = kurva interpolasi | Garis putus merah = kemiringan y'(x) | Segitiga merah = titik evaluasi",
        x = "x", y = "y"
      ) +
      theme_minimal(base_size = 13)
  })
  
  # Export Excel (.xlsx)
  output$export_excel <- downloadHandler(
    filename = function() {
      paste0("Output_Numerik_x", input$x_eval, ".xlsx")
    },
    content = function(file) {
      wb <- createWorkbook()
      addWorksheet(wb, "Data_Asli")
      writeData(wb, "Data_Asli", vals$df)
      
      addWorksheet(wb, "Tabel_Beda_Hingga")
      writeData(wb, "Tabel_Beda_Hingga", buat_tabel_beda(vals$df$x, vals$df$y))
      
      addWorksheet(wb, "Tabel_Beda_Terbagi")
      writeData(wb, "Tabel_Beda_Terbagi", buat_tabel_beda_terbagi(vals$df$x, vals$df$y))
      
      addWorksheet(wb, "Perbandingan_Interpolasi")
      writeData(wb, "Perbandingan_Interpolasi", comp_all_df())
      
      saveWorkbook(wb, file, overwrite = TRUE)
    }
  )
}

shinyApp(ui, server)
