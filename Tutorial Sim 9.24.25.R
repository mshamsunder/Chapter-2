# Load required packages
library(dplyr)
library(tidyverse)
library(nleqslv)
library(splines)
library(job)


inv_logit = function(x){
  return(exp(x)/(exp(x)+1))
}

# Set seed 
set.seed(123)

# PHQ 9 SIM --------------------------------------------------------------

phq_sim <- function() {
  # Baseline outcome B0 set to average baseline depression score
  # Based on typical clinical depression score ranges
  B0 <- 13.5  # Average baseline score -> Y00

  # L1 generation
  # Baseline PHQ 9
  L1 <- min(max(round(rnorm(1, mean = B0, sd = 2)), 0), 27)

  # e1(L1) -> nuisance function
  # the effect of L1 (phq9 at time 1) on Y

  e1 <- 0.2 * (L1 - 13.5) 

  # Treatment A1 probability
  # Randomized treatment
  A1 <- ifelse(L1 >=10, rbinom(1, 1, 0.7), rbinom(1, 1, 0.5))

  # L2 generation (S2), Causes A2
  # the presence of A1 (treatment) reduces L2 (by -1.5)
  # the higher the L1 (more depression), the lower the impact of A1 (less effective treatment)
  L2_mean <- ifelse(A1 == 0, min(max(L1 + 1, 0), 27), 
                              min(max(L1 - 1.5*A1 + 0.005*L1*A1, 0), 27))
  
  L2 <- min(max(rnorm(1, mean = L2_mean, sd = 2.5), 0), 27) 

  # mean at time 2 with L2 minus the counterfactual untreated outcome, no treatment at t2
  # mean at time 2 without L2
  # A1 interacts with L1
  conditional_mean_L1_only <- B0 + e1  # E[Y(a1,0)|S1]
  conditional_mean_L1_L2 <- B0 + e1 + 0.2 * (L2 - L2_mean)  #E[Y(a1,0)|S2(a1)] 
  
  # e2 -> nuisance function (the counterfactual untreated outcome, no treatment at t2) 
  e2 <- conditional_mean_L1_L2 - conditional_mean_L1_only 

  # Time 1 treatment effect  
  B1 <- c(-0.7, -0.05)  # Causal parameters psi for A1 and A1*L1
  gamma1 <- A1 * (B1[1] + B1[2] * L1)
  
  # Treatment A2 probability
  A2 <- ifelse(A1 == 1 & L2 >=10, rbinom(1, 1, 0.8), rbinom(1, 1, 0.5))
  
  # Time 2 treatment effect 
  B2 <- c(-1, -0.1)  # Causal parameters psi for A2 and A2*L1
  gamma2 <- A2 * (B2[1] + B2[2] * L2) 

  # Outcome Y with conditional mean structure
  Y <- B0 + e1 + gamma1 + e2 + gamma2 + rnorm(1, 0, 0.5) 

  return(c(
    B0 = B0, L1 = L1, A1 = A1, 
    L2 = L2,
    A2 = A2, 
    e1 = e1, 
    conditional_mean_L1_L2 = conditional_mean_L1_L2,
    conditional_mean_L1_only = conditional_mean_L1_only,
    gamma1 = gamma1, 
    e2 = e2, 
    gamma2 = gamma2, 
    Y = Y
  ))
}

#Number of observations
N <- 100000

#Dataset creation
data_phq <- replicate(N,phq_sim())
data_phq <- as.data.frame(t(data_phq))

#ID creation
data_phq <- data_phq %>% mutate(id = 1:N) %>% select(id, everything())

mean(data_phq$e1)
mean(data_phq$e2)

# Table 1 -----------------------------------------------------------------

#Demographics
#Baseline PHQ-9
summary(data_phq$L1)
sd(data_phq$L1)

#A1
table(data_phq$A1)

#L1 PHQ-9
summary(data_phq$L2)
sd(data_phq$L2)

#A2
table(data_phq$A2)

#Final PHQ-9
summary(data_phq$Y)
sd(data_phq$Y)

#Summary stats by treatment trajectory
data_phq %>% group_by(A1,A2) %>% 
  summarise(n = n(), 
            ml1 = round(mean(L1), 2),
            sd1 = round(sd(L1), 2),
            med1 = round(quantile(L1, probs = 0.5), 2),
            iqr1 = paste0(round(quantile(L1, probs = 0.25), 2), ", ",
                         round(quantile(L1, probs = 0.75), 2)),
            ml2 = round(mean(L2), 2),
            sd2 = round(sd(L2), 2),
            med2 = round(quantile(L2, probs = 0.5), 2),
            iqr2 = paste0(round(quantile(L2, probs = 0.25), 2), ", ",
                         round(quantile(L2, probs = 0.75), 2)),
            my = round(mean(Y), 2),
            sdy = round(sd(Y), 2),
            medy = round(quantile(Y, probs = 0.5), 2), 
            iqry = paste0(round(quantile(Y, probs = 0.25), 2), ", ",
                         round(quantile(Y, probs = 0.75), 2)),
            
            mg1g2 = mean(gamma1 + gamma2)) %>% View()


# G-Estimation ------------------------------------------------------------

#G-estimation
#Doubly robust estimation

#Treatment model for time 2
A2_mod <- glm(A2 ~ L2, data = data_phq, family = 'binomial')

#Predicted treatment probabilities for A2
data_phq$A2_hat <- predict(A2_mod, newdata = data_phq, type = 'response')

#No treatment model for A1, we know the randomization probabilities
A1_mod <- glm(A1 ~ L1, data = data_phq, family = 'binomial')
data_phq$A1_hat <- predict(A1_mod, newdata = data_phq, type = 'response')


#Estimating equation
#Psi is a 4 dimensional vector for the estimated parameters for both blip function at time 1 and time 2
#psi[1] and psi[2] are the blip parameters for time 1
#psi[3] and psi[4] are the blip parameters for time 2
est_eq_dr = function(psi,dat = data_phq){
  
  #Estimated counterfactual untreated outcome H for time 2:
  #(Y - treatment effect at time 2 (defined by psi parameters, A2, and L1)
  dat$H2 <- dat$Y-dat$A2*(psi[3]+ dat$L2*psi[4])
  
  #Model for the counterfactual untreated outcome
  H2_mod <- lm(H2 ~ bs(L2)*bs(L1)*A1, data = dat)
  
  #Predicted blipped down outcome, removing the treatment effect at time 2
  dat$H2_preds <- predict(H2_mod, newdata = dat)
  
  #Estimating equation where sequential exchangeability needs to hold at time 2
  #(dat$H2 - dat$H2_preds) -> second term of equation 9: H_tk (ψ)-E[H_tk (ψ)|A̅_(t-1),L_(t-1)]
  #(dat$A2 - dat$A2_hat) -> first term of equation 9: s_t (A̅_t ) - E[s_t (A̅_t )│A̅_(t-1) ]
  #cbind(rep(1, nrow(dat)), dat$L1) -> number of columns = number of blip function parameters 
  #   where the first parameter is psi*A_2 and the second parameter is psi*A_2*L1
  U2 <- (dat$H2 - dat$H2_preds)*(dat$A2 - dat$A2_hat)*cbind(rep(1, nrow(dat)), dat$L2)
  
  
  #Estimated counterfactual untreated outcome H for time t:
  #(Y - treatment effect at time 2 (defined by psi parameters, A2, and L2) 
  #   - treatment effect at time 1 (defined by psi parameters, A1, and L1)
  dat$H1 <- dat$Y - dat$A2*(psi[3] + dat$L2*psi[4]) - 
                    dat$A1*(psi[1] + dat$L1*psi[2])
  
  #Model for the counterfactual untreated outcome
  H1_mod <- lm(H1 ~ bs(L1), data = dat)
  
  #Predicted blipped down outcome at time 1 (removing the treatment effect at time 2, then time 1)
  dat$H1_preds <- predict(H1_mod, newdata = dat)
  
  #Estimating equation where sequential exchangeability needs to hold at time 1
  #cbind(rep(1, nrow(dat)), dat$L1) -> number of columns = number of blip function parameters 
  #   where the first parameter is psi*A_1 and the second parameter is psi*A_1*L1
  U1 <- (dat$H1 - dat$H1_preds)*(dat$A1 - dat$A1_hat)*cbind(rep(1, nrow(dat)), dat$L1)
  
  #colsums(U1) -> 
  #colsums(U2) ->
  #The solver will ensure that the column sums for U1 and U2 are = 0, that is what we are optimizing
  c(colSums(U1), colSums(U2))
}

#input test values for psi, here we use a vector length 4, each term is 0
solver <- nleqslv(x = rep(0, 4), fn = est_eq_dr)

#output is a 4 dimensional vector for the estimated parameters for both blip function at time 1 and time 2
#psi[1] and psi[2] are the blip parameters for time 1
#psi[3] and psi[4] are the blip parameters for time 2

psi_vals <- solver$x
psi_vals

# Bootstrapped CIs --------------------------------------------------------
#Run bootstraps in the background
job::job({
#Number of bootstraps
nboot <- 500

#create a place to store bootstrapped psis
#columns = number of psi parameters
#rows = number of bootstraps

psi_boots <- vector(mode ='list', length = nboot)
effect_boots <- vector(mode ='list', length = nboot)

#Number of unique patient ids
pts <- unique(data_phq$id)

#Bootstrap
for(b in 1:nboot){
  
  set.seed(b)
  
  #Sample with replacement
  sample_pts <- sample(1:length(pts), 
                                   length(pts), replace=T)

  #Creates a bootstrapped dataset from the original data, since each row = a unique patient we can use the vector sample_pts to index rows directly
  data_boot <- data_phq[sample_pts, ]

  data_boot$new_id <- rep(1:length(sample_pts))

  #Treatment model for time 2
  A2_mod_boot <- glm(A2 ~ L2, data = data_boot, family = 'binomial')

  #Predicted treatment probabilities for A2
  data_boot$A2_hat <- predict(A2_mod, newdata = data_boot, type = 'response')

  #No treatment model for A1, we know the randomization probabilities
  A1_mod_boot <- glm(A1 ~ L1, data = data_boot, family = 'binomial')
  data_boot$A1_hat <- predict(A1_mod, newdata = data_boot, type = 'response')

  #Estimating equation
  est_eq_dr_boot = function(psi, dat = data_boot){
    
    #Estimated counterfactual untreated outcome H for time 2:
    #(Y - treatment effect at time 2 (defined by psi parameters, A2, and L2)
    dat$H2 = dat$Y-dat$A2*(psi[3]+ dat$L2*psi[4])
    
    #Model for the counterfactual untreated outcome
    H2_mod = lm(H2 ~ bs(L2)*bs(L1)*A1, data = dat)
    
    #Predicted blipped down outcome, removing the treatment effect at time 2
    dat$H2_preds = predict(H2_mod,newdata=dat)
    
    #Estimating equation where sequential exchangeability needs to hold at time 2
    #(dat$H2 - dat$H2_preds) -> second term of equation 9: H_tk (ψ)-E[H_tk (ψ)|A̅_(t-1),L_(t-1)]
    #(dat$A2 - dat$A2_hat) -> first term of equation 9: s_t (A̅_t ) - E[s_t (A̅_t )│A̅_(t-1) ]
    #cbind(rep(1, nrow(dat)), dat$L1) -> number of columns = number of blip function parameters 
    #   where the first parameter is psi*A_2 and the second parameter is psi*A_2*L2
    U2 <- (dat$H2 - dat$H2_preds)*(dat$A2 - dat$A2_hat)*cbind(rep(1, nrow(dat)), dat$L2)
    
    
    #Estimated counterfactual untreated outcome H for time t:
    #(Y - treatment effect at time 2 (defined by psi parameters, A2, and L1) 
    #   - treatment effect at time 1 (defined by psi parameters, A1, and L0)
    dat$H1 <- dat$Y - dat$A2*(psi[3] + dat$L2*psi[4]) - 
                      dat$A1*(psi[1] + dat$L1*psi[2])
    
    #Model for the counterfactual untreated outcome
    H1_mod <- lm(H1 ~ bs(L1), data = dat)
    
    #Predicted blipped down outcome at time 1 (removing the treatment effect at time 2, then time 1)
    dat$H1_preds <- predict(H1_mod, newdata = dat)
    
    #Estimating equation where sequential exchangeability needs to hold at time 1
    #cbind(rep(1, nrow(dat)), dat$L0) -> number of columns = number of blip function parameters 
    #   where the first parameter is psi*A_1 and the second parameter is psi*A_1*L1
    U1 <- (dat$H1 - dat$H1_preds)*(dat$A1 - dat$A1_hat)*cbind(rep(1, nrow(dat)), dat$L1)
    
    #colsums(U1) -> 
    #colsums(U2) ->
    #The solver will ensure that the column sums for U1 and U2 are = 0, that is what we are optimizing
    c(colSums(U1),colSums(U2))
  }
  
  #Input test values for psi, here we use a vector length 4, each term is 0
  solver_boot <- nleqslv(x = rep(0, 4), fn = est_eq_dr_boot)
  
  #Save psi estimates for each run of bootstrap
  psi_boots[[b]] <- solver_boot$x
  
  #Get mean effect estimates for time 1 and time 2
  effs1 <- data_boot %>% mutate(set_A1 = 1) %>% rowwise() %>% 
              mutate(eff1 = (solver_boot$x[1] + solver_boot$x[2]*L1)*set_A1) %>% select(eff1)
  effs2_1 <- data_boot %>% filter(A1 == 1 & A2 == 1) %>% rowwise() %>% 
              mutate(eff2_1 = (solver_boot$x[3] + solver_boot$x[4]*L2)*A2) %>% select(eff2_1)
  effs2_0 <- data_boot %>% filter(A1 == 0 & A2 == 1) %>% rowwise() %>% 
              mutate(eff2_0 = (solver_boot$x[3] + solver_boot$x[4]*L2)*A2) %>% select(eff2_0)

  
  effect_boots[[b]] <- c(mean(effs1$eff1), mean(effs2_1$eff2_1), mean(effs2_0$eff2_0))

  }
})
#Parameter estimates and 95% CIs
    psi_boots_df <- data.frame(psi_boots)
    
    #Blip model 1, term 1
        paste0(
        round(psi_vals[1], 3), " (", 
        round((psi_vals[1] - 1.96*sd(psi_boots_df[1,])), 3), ", ",
        round((psi_vals[1] + 1.96*sd(psi_boots_df[1,])), 3), ")"
        )
    #Blip model 1, term 2
        paste0(
        round(psi_vals[2], 3), " (", 
        round((psi_vals[2] - 1.96*sd(psi_boots_df[2,])), 3), ", ",
        round((psi_vals[2] + 1.96*sd(psi_boots_df[2,])), 3), ")"
        )
    #Blip model 2, term 1
        paste0(
        round(psi_vals[3], 3), " (", 
        round((psi_vals[3] - 1.96*sd(psi_boots_df[3,])), 3), ", ",
        round((psi_vals[3] + 1.96*sd(psi_boots_df[3,])), 3), ")"
        )
    #Blip model 2, term 2
        paste0(
        round(psi_vals[4], 3), " (", 
        round((psi_vals[4] - 1.96*sd(psi_boots_df[4,])), 3), ", ",
        round((psi_vals[4] + 1.96*sd(psi_boots_df[4,])), 3), ")"
        )

# Answers to our research questions #1 ----------------------------------------

#Observed Time 1 effect
#standardaized across L1
time1_eff_df <- data_phq %>% mutate(set_A1 = 1) %>%  rowwise() %>%
              mutate(eff1 = (psi_vals[1] + psi_vals[2]*L1)*set_A1) %>% 
              select(id, A1, L1, eff1, Y)
        
  mean_t1eff <- mean(time1_eff_df$eff1)
  #-1.377894
  
  #Effect estimates and 95% CIs
    effect_boots_df <- data.frame(effect_boots)

        paste0(
        round(mean_t1eff, 3), " (", 
        round((mean_t1eff - 1.96*sd(effect_boots_df[1,])), 3), ", ",
        round((mean_t1eff + 1.96*sd(effect_boots_df[1,])), 3), ")"
        )

#Observed Time 2 effect
#filer to A1 = 1
time2_1_eff_df <- data_phq %>% filter(A1 ==1 & A2 ==1) %>% 
              mutate(eff2_1 = (psi_vals[3] + psi_vals[4]*L2)*A2) %>% 
              select(id, A1, A2, L2, eff2_1)
        
  mean_t2_1eff <- mean(time2_1_eff_df$eff2_1)
  #-2.254938

        paste0(
        round(mean_t2_1eff, 3), " (", 
        round((mean_t2_1eff - 1.96*sd(effect_boots_df[2,])), 3), ", ",
        round((mean_t2_1eff + 1.96*sd(effect_boots_df[2,])), 3), ")"
        )

#Observed Time 2 effect
#filer to A1 = 0
time2_0_eff_df <- data_phq %>% filter(A1 ==0 & A2 == 1) %>% 
              mutate(eff2_0 = (psi_vals[3] + psi_vals[4]*L2)*A2) %>% 
              select(id, A2, L2, eff2_0)
        
  mean_t2_0eff <- mean(time2_0_eff_df$eff2_0)
  #-2.44784

        paste0(
        round(mean_t2_0eff, 3), " (", 
        round((mean_t2_0eff - 1.96*sd(effect_boots_df[3,])), 3), ", ",
        round((mean_t2_0eff + 1.96*sd(effect_boots_df[3,])), 3), ")"
        )

#counterfactual untreated outcome
data_phq_y00 <- data_phq %>% rowwise() %>%  
              mutate(eff1 = (psi_vals[1] + psi_vals[2]*L1)*A1,
                     eff2 = (psi_vals[3] + psi_vals[4]*L2)*A2,
                     eff12 = (psi_vals[1] + psi_vals[2]*L1)*A1 + 
                             (psi_vals[3] + psi_vals[4]*L2)*A2,
                     Y00 =  Y-eff12)
        
data_phq_y00 %>% group_by(A1, A2) %>% summarise(meanY = mean(Y),
                                                meanY00 = mean(Y00)) 
effects1data <- data.frame(L1 = seq(0,27,1),
                           A1 = rep(1, 28))
effects1data <- effects1data %>% rowwise() %>%
  mutate(eff1 = (psi_vals[1] + psi_vals[2]*L1)*A1)

effects2data <- data.frame(L2 = seq(0,27,1),
                           A2 = rep(1, 28))
effects2data <- effects2data %>% rowwise() %>%
  mutate(eff2 = (psi_vals[3] + psi_vals[4]*L2)*A2)
