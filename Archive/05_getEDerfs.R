library(tidyverse)

pred_df <- read_tsv("pred_df/pred_df.tsv") %>% arrange(x)
pred_df 
summary(pred_df)

which(abs(pred_df$x - 20) < 0.01)

recenter <- as.vector(pred_df[114, ] - 1)

for(j in 2:ncol(pred_df)) {
  pred_df[, j] <- pred_df[, j] - recenter[j]
}

pred_df_long <- pred_df %>% pivot_longer(cols = SE:NGP)

ggplot(pred_df_long) + 
  geom_hline(yintercept = 1.0) +
  geom_line(aes(x = x, y = value)) +
  facet_wrap(~name)

out <- pred_df_long %>%
  filter(!is.na(value)) %>%
  rename(temp = x, rr = value, region = name) %>%
  select(region, temp, rr) %>%
  mutate(mmt = 20) %>%
  arrange(region, temp)

write_csv(x = out, file = 'ed_erfs.csv')
