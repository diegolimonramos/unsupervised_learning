# ===============================================
# WDBC - PCA (versión lista para RStudio)
# Carga con file.choose() y fixes de librerías/funciones
# ===============================================

# --- Paquetes ---
# Si te falta alguno, descomenta e instala:
# pkgs <- c("tidymodels","tidyverse","knitr","kableExtra","GGally","psych","ggplot2",
#           "broom","Hmisc","scales","recipes","plotly","ggforce","tidytext",
#           "FactoMineR","factoextra","ggcorrplot","rstatix","ggfortify")
# install.packages(setdiff(pkgs, rownames(installed.packages())), dependencies = TRUE)

library(tidymodels)
library(tidyverse)
library(knitr)
library(kableExtra)
library(GGally)
library(psych)
library(ggplot2)
library(broom)
library(Hmisc)
library(scales)
library(recipes)
library(plotly)
library(ggforce)
library(tidytext)
library(FactoMineR)  
library(factoextra)
library(ggcorrplot)
library(rstatix)     # <- para cor_mat(), cor_get_pval(), etc.
library(ggfortify)   # <- para autoplot(prcomp)

theme_set(theme_bw(16))

# --- Cargar datos (opción 1: seleccionar archivo) ---
# Selecciona: BreastCancerDiagnosisWisconsin.csv
df <- read_csv("C:/Users/Diego/Desktop/Diplomado Ciencia de datos/Modulo 6/BreastCancerDiagnosisWisconsin.csv")

# Comprobaciones básicas
print(dim(df))
glimpse(df)
print(head(df))

# --- Limpieza mínima ---
# Aseguramos que diagnosis sea factor y que "B" sea la categoría de referencia
if(!"diagnosis" %in% names(df)){
  stop("No encuentro la columna 'diagnosis' en el CSV. Revisa encabezados del archivo.")
}
df <- df %>% mutate(diagnosis = factor(diagnosis))
# Si existe la categoría B, la ponemos como referencia
if("B" %in% levels(df$diagnosis)){
  df <- df %>% mutate(diagnosis = relevel(diagnosis, ref = "B"))
}

# Subconjunto numérico (para correlaciones y PCA)
num_dat <- df %>% select(where(is.numeric))

# =====================================================
# Exploración
# =====================================================
# Valores faltantes
print(colSums(is.na(df)))
print(summary(df))

# Resumen numérico tabulado
apply(num_dat, 2, function(x) round(summary(x), 3)) %>% 
  kbl() %>%
  kable_styling(bootstrap_options = c("striped","hover","bordered")) %>% 
  kable_paper() %>%
  scroll_box(width = "100%", height = "320px")

# Distribución de la variable objetivo
df %>%
  count(diagnosis) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = diagnosis, y = n)) +
  geom_col() +
  geom_text(aes(label = paste0(n, " | ", scales::percent(prop, accuracy = 0.01))), 
            nudge_y = 10) +
  ggtitle("Porcentajes de resultados de biopsia") +
  theme_gray()

# Medias de columnas numéricas
print(colMeans(df %>% select(where(is.numeric)), na.rm = TRUE))

# Histogramas
num_dat %>% 
  pivot_longer(1:ncol(num_dat), names_to = "Variable", values_to="Score") %>%
  ggplot(aes(x=Score)) + 
  geom_histogram(aes(y = ..density..), bins=20, colour = 3, fill = "darkmagenta") +
  facet_wrap(~Variable, ncol = 4, scales = "free" ) + 
  theme_minimal()

# Boxplots
num_dat %>% 
  pivot_longer(1:ncol(num_dat), names_to = "Variable", values_to="Score") %>%
  ggplot(aes(y=Score)) + 
  geom_boxplot(aes(fill="darkred"), colour = 3, show.legend = FALSE) +
  facet_wrap(~Variable, ncol = 4, scales = "free" ) + 
  theme_minimal()

# Densidades
num_dat %>% 
  pivot_longer(1:ncol(num_dat), names_to = "Variable", values_to="Score") %>%
  ggplot(aes(x=Score)) + 
  geom_density(aes(fill="darkred"), colour = 3, show.legend = FALSE) +
  facet_wrap(~Variable, ncol = 4, scales = "free" ) + 
  theme_minimal()

# Comparaciones por diagnóstico
df_long <- df %>% pivot_longer(-diagnosis, names_to = "predictor", values_to = "value")

theme_set(theme_light())

df_long %>% 
  ggplot(aes(x = diagnosis, y = value, fill = predictor)) +
  geom_boxplot() + 
  facet_wrap(~ predictor, scales = "free", ncol = 4) +
  theme(legend.position = "none") +
  labs(title = "Comparación vía box-plot")

df_long %>% 
  ggplot(aes(value, fill = diagnosis)) +
  geom_histogram(color = "white") +
  facet_wrap(~predictor, scales = "free", ncol= 4) +
  labs(title = "Comparación vía histograma") +
  theme_light()

df_long %>% 
  ggplot(aes(value, fill = diagnosis)) +
  geom_density(color = "white") +
  facet_wrap(~predictor, scales = "free", ncol= 4) +
  labs(title = "Comparación a través de densidad") +
  theme_light()

# ggpairs (tomamos primeras 10 numéricas para que no sea muy pesado)
num_first10 <- names(num_dat)[1:min(10, ncol(num_dat))]
GGally::ggpairs(df %>% select(diagnosis, all_of(num_first10)), 
                mapping = aes(color = diagnosis))

# =====================================================
# Estructura de correlación
# =====================================================
cor_spearman <- cor(num_dat, method = "spearman", use = "pairwise.complete.obs")
ggcorrplot(cor_spearman, type = "lower", show.diag = TRUE, lab = TRUE, lab_size = 2.7)

# Determinante, KMO y Bartlett
print(det(cor_spearman))
print(psych::KMO(cor_spearman))
print(psych::cortest.bartlett(cor_spearman, n = nrow(num_dat)))

# rstatix helpers
cor_df1 <- rstatix::cor_mat(num_dat, method = "pearson")
print(cor_df1)

format(c(0.000123, 123456), scientific = FALSE)
format(value, scientific=FALSE)
rstatix::cor_get_pval(cor_df1) %>% print()

cor_df1 %>%
  rstatix::cor_reorder() %>%
  rstatix::pull_lower_triangle() %>%
  rstatix::cor_plot(label = TRUE)

cor_df1 %>% rstatix::cor_gather() %>% print(n=Inf)

# =====================================================
# PCA (base R + broom + ggfortify)
# =====================================================
pca_fit <- prcomp(num_dat, center = TRUE, scale. = TRUE)
str(pca_fit)
print(pca_fit)

# Varianza explicada (broom::tidy)
pcs_tidy <- broom::tidy(pca_fit, matrix = "pcs")
print(pcs_tidy, n = Inf)

eigs_tidy <- broom::tidy(pca_fit, matrix = "eigenvalues")
print(eigs_tidy)

# Scree plots
pcs_tidy %>%
  ggplot(aes(x = PC, y = percent)) +
  geom_col(fill = "magenta", alpha = 0.7) +
  geom_point(size = 2) +
  geom_line(size = 1.1) +
  scale_y_continuous(labels = scales::label_percent(), breaks = scales::breaks_pretty(n=6)) +
  labs(y = "Varianza explicada", title = "Scree plot")

pcs_tidy %>%
  ggplot(aes(x = PC, y = cumulative)) +
  geom_col(fill = "#CC0033", alpha = 0.7) +
  geom_point(size = 2) +
  geom_line(size = 1.1) +
  scale_y_continuous(labels = scales::label_percent(), breaks = scales::breaks_pretty(n=6)) +
  labs(y = "Varianza explicada acumulada", title = "Scree plot")

# Scores con diagnóstico y varianza para ejes
variance_exp <- broom::tidy(pca_fit, matrix = "pcs") %>% 
  distinct(PC, percent) %>% arrange(PC) %>% pull(percent)

scores <- as.data.frame(pca_fit$x) %>% bind_cols(df %>% select(diagnosis))

ggplot(scores, aes(PC1, PC2)) +
  geom_point() +
  labs(x = paste0("PC1: ", round(variance_exp[1]*100), "%"),
       y = paste0("PC2: ", round(variance_exp[2]*100), "%"),
       title = "Gráfica de componentes principales")

ggplot(scores, aes(PC1, PC2, color = diagnosis)) +
  geom_point() +
  labs(x = paste0("PC1: ", round(variance_exp[1]*100), "%"),
       y = paste0("PC2: ", round(variance_exp[2]*100), "%"),
       title = "Gráfica de componentes principales")

scores %>%
  ggplot(aes(x = diagnosis, y = PC1, color = diagnosis)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge()) +
  labs(y = paste0("PC1: ", round(variance_exp[1]*100), "%")) +
  theme(legend.position = "top")

scores %>%
  ggplot(aes(x = diagnosis, y = PC2, color = diagnosis)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge()) +
  labs(y = paste0("PC2: ", round(variance_exp[2]*100), "%")) +
  theme(legend.position = "top")

# autoplot con ggfortify
#ggfortify::autoplot(pca_fit, data = df, colour = "diagnosis", alpha = 0.7, size = 2) +
 # ggtitle("PCA: Biopsias tumores de mama") +
  #theme_minimal()

autoplot(
  pca_fit, 
  data = df, 
  colour = "diagnosis", 
  alpha = 0.7, 
  size = 2
) +
  ggtitle("PCA: Biopsias tumores de mama") +
  theme_minimal()



# Cargas (contribuciones) por componente
#broom::tidy(pca_fit, matrix = "pcs") %>%
 # mutate(terms = tidytext::reorder_within(terms, abs(value), PC)) %>%
  #ggplot(aes(abs(value), terms, fill = value > 0)) +
  #geom_col() +
  #facet_wrap(~PC, scales = "free_y") +
  #tidytext::scale_y_reordered() +
  #labs(x = "Valor absoluto de la contribución", y = NULL, fill = "¿Positiva?")

pcs_tidy <- broom::tidy(pca_fit, matrix = "pcs") %>% 
  mutate(PC = as.factor(PC)) %>% 
  group_by(PC) %>% 
  mutate(terms_reord = tidytext::reorder_within(`terms`, abs(value), PC)) %>% 
  ungroup()

ggplot(pcs_tidy, aes(abs(value), terms_reord, fill = value > 0)) +
  geom_col() +
  facet_wrap(~ PC, scales = "free_y") +
  tidytext::scale_y_reordered() +
  labs(x = "Valor absoluto de la contribución", y = NULL, fill = "¿Positiva?")



# =====================================================
# PCA con recipes (tidymodels)
# =====================================================
wdbc_recipe <-
  recipe(~ ., data = df) %>% 
  update_role(diagnosis, new_role = "id") %>% 
  step_normalize(all_predictors()) %>%
  step_pca(all_predictors(), num_comp = 10, id = "pca") %>% 
  prep()

wdbc_pca <- tidy(wdbc_recipe, id = "pca")
print(wdbc_pca)

# Scree con recipes
tidy(wdbc_recipe, id = "pca", type = "variance") %>% 
  filter(terms == "percent variance") %>% 
  ggplot(aes(x = component, y = value)) + 
  geom_col(fill = "#B53389") + 
  xlim(c(0, 30)) + 
  labs(x="PC", y="% de varianza", title="Scree plot (recipes)")

tidy(wdbc_recipe, id = "pca", type = "variance") %>% 
  filter(terms == "cumulative percent variance") %>% 
  ggplot(aes(x = component, y = value)) + 
  geom_col(fill = "#F25E52") + 
  xlim(c(0, 30)) + 
  labs(x="PC", y="% acumulado de varianza", title="Scree plot (recipes)")

# Top variables por componente
wdbc_pca %>%
  filter(component %in% paste0("PC", 1:6)) %>%
  group_by(component) %>%
  slice_max(order_by = abs(value), n = 8) %>%
  ungroup() %>%
  mutate(terms = tidytext::reorder_within(terms, abs(value), component)) %>%
  ggplot(aes(abs(value), terms, fill = value > 0)) +
  geom_col() +
  facet_wrap(~component, scales = "free_y") +
  tidytext::scale_y_reordered() +
  labs(x = "Valor absoluto de la contribución", y = NULL, fill = "¿Positiva?")

# Proyección PC1-PC2 con etiquetas
#juice(wdbc_recipe) %>%
 # ggplot(aes(PC1, PC2, label = diagnosis)) +
  #geom_point(aes(color = diagnosis), alpha = 0.7, size = 2) +
  #geom_text(check_overlap = TRUE, hjust = "inward") +
  #labs(color = NULL)


wdbc_recipe <- 
  recipe(diagnosis ~ ., data = df) %>% 
  step_normalize(all_predictors()) %>%
  step_pca(all_predictors(), num_comp = 5, id = "pca") %>%
  prep()

df_pca <- juice(wdbc_recipe)
names(df_pca) # aquí deberían aparecer PC1, PC2, diagnosis

df_pca %>% 
  ggplot(aes(PC1, PC2, label = diagnosis)) +
  geom_point(aes(color = diagnosis), alpha = 0.7, size = 2) +
  geom_text(check_overlap = TRUE, hjust = "inward") +
  labs(color = NULL)

# =====================================================
# 3D (opción interactiva con plotly)
# =====================================================
df_scores <- cbind(df, as.data.frame(pca_fit$x))
plot_ly(df_scores, x = ~PC1, y = ~PC2, z = ~PC3, color = ~diagnosis) %>%
  add_markers() %>%
  layout(scene = list(xaxis = list(title = 'PC1'),
                      yaxis = list(title = 'PC2'),
                      zaxis = list(title = 'PC3')))

# =====================================================
# PCA con FactoMineR + factoextra (gráficos adicionales)
# =====================================================
res.pca <- FactoMineR::PCA(num_dat, scale.unit = TRUE, graph = FALSE)

factoextra::fviz_pca_var(res.pca,
             alpha.var = "contrib",
             col.var = "contrib", 
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             title = 'Influencia de las variables en PC1 y PC2',
             repel = TRUE)

factoextra::fviz_pca_ind(res.pca,
             col.ind = "contrib", 
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             title='Distribución de individuos en PC1 y PC2',
             repel = TRUE)

factoextra::fviz_pca_biplot(res.pca, repel = TRUE,
                title='Biplot',
                col.var = "#2E9FDF",
                col.ind = "#696969")

# Biplot coloreado por diagnóstico (requiere que diagnosis tenga longitud nrow(df))
factoextra::fviz_pca_biplot(res.pca, repel = TRUE,
                col.var = "blue", 
                col.ind = df$diagnosis, 
                palette = c("#00AFBB", "#E7B800", "#FC4E07"),
                addEllipses = TRUE, ellipse.level = 0.95)

# Fin del script
