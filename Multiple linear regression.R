library(broom)
library(ggplot2)
library(dplyr)
expr <- read.table("GSE47460_GPL6480_matrix.txt" , sep = "\t" , header = T , row.names = 1)
anno <- read.csv("GSE47460_GPL6480_sampleInfo.csv")
anno$gender <- unlist(lapply(strsplit(anno$gender , "-"), "[", 2))
anno$age <- unlist(lapply(strsplit(anno$age , ": "), "[", 2))


expr1 <- read.table("GSE47460_GPL14550_matrix.txt" , sep = "\t" , header = T , row.names = 1)
anno1 <- read.csv("GSE47460_GPL14550_sampleInfo.csv")
anno1$gender <- unlist(lapply(strsplit(anno1$gender , "-"), "[", 2))
anno1$age <- unlist(lapply(strsplit(anno1$age , ": "), "[", 2))

dat <- data.frame(
  fev1    = c(as.numeric(anno$predicted_fev1_pre_bd) , as.numeric(anno1$predicted_fev1_pre_bd)),
  NPM1    = c(as.numeric(expr["NPM1", ]) , as.numeric(expr1["NPM1", ])),
  WWTR1   = c(as.numeric(expr["WWTR1", ]) , as.numeric(expr1["WWTR1", ])),
  age     = c(as.numeric(anno$age) , as.numeric(anno1$age)),
  gender  = factor(c(anno$gender , anno1$gender), levels = c("Male", "Female")),
  disease = c(anno$disease, anno1$disease)
)
dat <- na.omit(dat)
dat <- dat[dat$disease != "COPD", ]

lm_model <- lm(fev1 ~ NPM1 + WWTR1 + age + gender, data = dat)

summary(lm_model)

forest_data <- tidy(lm_model, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>% 
  transmute(
    variable = term,
    beta = estimate,     
    CI_low = conf.low,
    CI_high = conf.high,
    p_value = p.value
  ) %>%
  mutate(
    variable_label = case_when(
      variable == "NPM1"         ~ "NPM1",
      variable == "WWTR1"        ~ "WWTR1",
      variable == "age"          ~ "Age",
      variable == "genderFemale" ~ "Gender",
      TRUE ~ variable
    ),
    sig_label = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  mutate(variable_label = factor(variable_label, levels = rev(variable_label)))

print(forest_data)

ggplot(forest_data, aes(x = beta, y = variable_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60", linewidth = 0.4) +
  geom_errorbarh(
    aes(xmin = CI_low, xmax = CI_high),
    height = 0.2,
    linewidth = 0.6,
    color = "black"
  ) +
  geom_point(size = 3.5, color = "black", shape = 16) +
  geom_text(
    aes(label = sig_label),
    x = max(forest_data$CI_high) * 1.15,
    size = 4
  ) +
  labs(
    x = "Regression coefficient β (95% CI)",
    y = NULL,
    title = "Lung FEV1 (GSE47460) | Adjusted for age and gender"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 11)
  )

ggsave("NPM1_WWTR1_FEV1(GSE47460)_Lung.pdf", width = 5, height = 4, dpi = 300)
