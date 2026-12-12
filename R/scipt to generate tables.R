library(dplyr)
library(flextable)
library(officer)

# 1. Mantém todas as colunas (inclusive as que têm NA) e pega as 25 primeiras linhas
df_tabela <- m$selected_models|>
  slice(1:20) |>
  # Remove colunas que são 100% NA (como AUC e pROC no seu exemplo)
  select(where(~ !all(is.na(.)))) |>
  mutate(across(where(is.numeric), ~ round(.x, 3)))
colnames(df_tabela)

# 2. Cria e estiliza a tabela mantendo os NAs
ft <- flextable(df_tabela) |>
  # set_header_labels(
  #   R_multiplier = "RM",
  #   Omission_rate_at_10.mean = "Om. 10% Mean",
  #   Mean_AUC_ratio_at_10.mean = "AUC 10% Mean",
  #   pval_pROC_at_10.mean = "pROC 10% Mean",
  #   Omission_rate_at_10.sd = "Om. 10% SD",
  #   Mean_AUC_ratio_at_10.sd = "AUC 10% SD",
  #   pval_pROC_at_10.sd = "pROC 10% SD",
  #   Omission_rate_at_20.mean = "Om. 20% Mean",
  #   Mean_AUC_ratio_at_20.mean = "AUC 20% Mean",
  #   pval_pROC_at_20.mean = "pROC 20% Mean",
  #   Omission_rate_at_20.sd = "Om. 20% SD",
  #   Mean_AUC_ratio_at_20.sd = "AUC 20% SD",
  #   pval_pROC_at_20.sd = "pROC 20% SD",
  #   Parameters = "Params",
  #   Is_concave = "Concave"
  # ) |>
  theme_booktabs() |>
  font(fontname = "Arial", part = "all") |>
  fontsize(size = 7, part = "body") |>
  fontsize(size = 8, part = "header") |>
  bold(part = "header") |>
  align(align = "center", part = "all") |>
  align(j = "Formulas", align = "left", part = "body") |>
  # # Opcional: destaca células NA em cinza claro para facilitar a leitura
  # bg(i = ~ is.na(Mean_AUC_ratio_at_10.mean), j = "Mean_AUC_ratio_at_10.mean", bg = "#F4F4F4") |>
  set_table_properties(layout = "autofit", width = 1)
ft
# 3. Salva em .docx em orientação paisagem
doc <- read_docx() |>
  # body_add_par("Resultados da Calibração (Top 25 modelos)", style = "heading 1") |>
  body_add_flextable(value = ft) |>
  body_end_section_landscape()

print(doc,
      target = file.path(my_dir, "tabela_selecionado.docx"))

library(terra)

# 1. Abrir o dispositivo gráfico PNG (ajuste largura, altura e resolução conforme precisar)
png(
  filename = "ocorrencias_calibracao_validacao.png",
  width = 2200,
  height = 1600,
  res = 300
)

# 2. Ajustar margens: c(baixo, esquerda, cima, direita)
# Aumentar a margem direita dá espaço extra se quiser colocar a legenda fora da área do mapa
par(mar = c(4.5, 4.5, 3, 2), family = "sans")

# 3. Plotar o raster/vetor base (ca) com paleta suave e sem legenda automática bagunçada
# Se 'ca' for um SpatRaster contínuo, uma paleta cinza/neutra destaca bem os pontos:
pal_ca <- gray.colors(50, start = 0.92, end = 0.65)

plot(
  ca,
  col = pal_ca,
  axes = TRUE,
  box = TRUE,
  mar = NA,               # respeita o par(mar) definido acima
  plg = list(             # ajusta barra de legenda do raster, se aplicável
    title = "CA",
    cex = 0.85,
    shrink = 0.8
  ),
  main = "Registros de Ocorrência: Calibração vs. Validação",
  cex.main = 1.2,
  cex.axis = 0.9
)

# 4. Adicionar pontos de calibração (pts)
plot(
  pts,
  add = TRUE,
  col = "#009E73",
  pch = 16,               # círculo preenchido
  cex = 0.9
)

# 5. Adicionar pontos independentes de validação (new_pts)
plot(
  new_pts,
  add = TRUE,
  col = "#D55E00",
  pch = 17,               # triângulo preenchido (ajuda na leitura em P&B e daltonismo)
  cex = 0.95
)

# 6. Adicionar legenda no canto do gráfico
legend(
  x = "bottomleft",       # pode usar "topleft", "topright", "bottomright" ou coordenadas c(x, y)
  legend = c(
    "Calibração (pts)",
    "Validação independente (new_pts)"
  ),
  col = c("#009E73", "#D55E00"),
  pch = c(16, 17),
  pt.cex = 1.1,
  cex = 0.9,
  bg = "white",           # fundo branco semi-opaco/sólido para não sobrepor linhas
  box.col = "grey70",     # borda discreta da caixa da legenda
  inset = 0.02            # pequeno afastamento das bordas do plot
)

# 7. Finalizar e salvar o arquivo PNG
dev.off()


