library(survival)

med_to_rate <- function(med){
  
  
  12*log(2)/(med)
}

month_12_to_rate <- function(month_12){
  -log(month_12)
}

##based on staggered opening of sites recruitment
recruit_times_prep <- c(2,2,4,8,10,14,16,18,20,24,22,24,26,26,28,30,30,30,30,32,32,32,32,32,32,32,32,32,36,36,36)/2

##number of patients
print(sum(recruit_times_prep))

get_trial_data <- function(n_total,null_lambda,alt_lambda,censor_rate,accural=2.5,follow_up=1,recruit_times_prep){
  
  
  patNo <- 1:n_total
  
  ##randomise - simple randomisation
  allocation <- rbinom(n_total,1,0.5)
  
  ##simulate when events would happen, relative to randomisation
  event_times_relative <- 
    allocation*rexp(n_total,rate=alt_lambda) + ## if they are  allocated to experimental treatment
    (1-allocation)*rexp(n_total,rate=null_lambda) ## if they are allocated to control treatment 
  
  ##assume even recruitment across period
  if(length(recruit_times_prep) != length(0:floor(accural*12))){
    warning(paste0("Recruitment times and accural period are not compatable! length(recruit_times_prep) must be equal to length(0:floor(accural*12))"))
    
    ##exit function
    return(NULL)
  }else{
    ##recruitement times according to staggered recruitment
    recruit_times <- rep((0:floor(accural*12))/12,times=recruit_times_prep)
  }
  
  ##Event time with point of origin as start of trial, provided patient is not censored before
  event_times_actual <- recruit_times+event_times_relative
  
  ##Time at which point patient would become censored (assumption that it is independent of event time) from randomisation
  censor_times_relative <- rexp(n_total,rate=censor_rate)
  
  ##Time at which point patient would become censored with point of origin as start of trial
  censor_times_actual <- recruit_times+censor_times_relative
  
  ##end of followup for patient point of origin randomisation
  end_time_relative <- accural+follow_up - recruit_times
  
  ##was the patient observed?
  #patient is observed if their event is before the censor time, and before end of followup
  observed <- 1*( (event_times_actual <=censor_times_actual) & (event_times_actual <= accural+follow_up))
  
  ##if patient was not observed their outcome is their event time, else it is the minimum of their censor_time, or the end of trial
  all_times_relative <- observed*event_times_relative + (1-observed)*censor_times_relative
  
  ##if their censor time is past the followup period the censor time is the end of trial
  all_times_relative[(censor_times_relative > accural+follow_up) & (observed==0)] <- end_time_relative[(censor_times_relative > accural+follow_up) & (observed==0)]
  
  all_times_actual <- all_times_relative+recruit_times
  
  
  
  data.frame(
    patNo=patNo,
    allocation=allocation,         
    recruit_times=recruit_times,
    event_times_relative=event_times_relative,
    event_times_actual=event_times_actual,
    censor_times_relative=censor_times_relative,
    censor_times_actual=censor_times_actual,
    all_times_relative=all_times_relative,
    all_times_actual=all_times_actual,
    observed=observed
  )
  
  
  
}

#trial_data <- get_trial_data(452,1.188,0.83178,censor_rate=0.2,accural=2)

interim_score <- function(trial_data,events=c(50,75,100,125,150,175,200,225,250,275,300,325)){
  
  n <- dim(trial_data)[1]
  
  trial_data_sorted <- trial_data[order(trial_data$all_times_actual),]
  
  cum_obs <- cumsum(trial_data_sorted$observed)
  
  l_events <- length(events)
  
  n_events <- sum(trial_data_sorted$observed)
  
  p_val <- numeric(l_events+1)
  no_pats_at_interim <- numeric(l_events+1)
  time_into_trial <- numeric(l_events+1)
  n_recruited <- numeric(l_events+1)
  last_ob <- numeric(l_events)
  
  for(i in 1:l_events){
    
    curr_n_events <- events[i]
    
    if(curr_n_events > n_events){
      ##Not possible to do interim check if we never see the 
      p_val[i] <- 1.1
      time_into_trial[i] <- trial_data_sorted$all_times_actual[n]
      n_recruited[i] <- n
    }else{
      
      ##find data available after X events
      last_ob[i] <- which(curr_n_events==cum_obs)[1]
      
      ##find how long into the trial the X event occured
      time_into_trial[i] <- trial_data_sorted$event_times_actual[last_ob[i]]
      
      ##find the last patient recruited
      curr_patNo <- max(trial_data$patNo[trial_data$recruit_times <= time_into_trial[i]])
      n_recruited[i] <- curr_patNo
      
      ##only consider data up to interim
      curr_dat <- trial_data[1:curr_patNo,]
      
      ##if event has not occurred for patients at the interim analysis mark them as censored, and change their time to the time of the interim
      curr_dat$observed[curr_dat$all_times_actual > time_into_trial[i]] <- 0
      curr_dat$all_times_relative[curr_dat$all_times_actual > time_into_trial[i]] <- time_into_trial[i] - curr_dat$recruit_times[curr_dat$all_times_actual > time_into_trial[i]]
      
      
      ##find p-value
      
      log_rank_res <- survdiff(Surv(all_times_relative,observed)~allocation,data=curr_dat)
      
      ##do not care if it is efficacious - only testing for futility - check for direction
      if(log_rank_res$obs[1] > log_rank_res$exp[1]){
        p_val[i] <- 1 - log_rank_res$pvalue/2
      }else{
        p_val[i] <- log_rank_res$pvalue/2
      }
      
    }
    
  }
  
  ##do full test
  n_recruited[i+1] <- n
  time_into_trial[i+1] <- max(trial_data$all_times_actual)
  
  log_rank_res <- survdiff(Surv(all_times_relative,observed)~allocation,data=trial_data)
  ##only care if it is efficacious at final
  if( log_rank_res$obs[1] > log_rank_res$exp[1]){
    p_val[i+1] <- log_rank_res$pvalue/2
  }else{
    p_val[i+1] <- 1 - log_rank_res$pvalue/2
  }
  
  return(data.frame(
    events=c(events,n_events),
    time_into_trial=time_into_trial,
    p_val=p_val,
    n_recruited=n_recruited
    
    )
  )
  
}

get_cut_offs <- function(n_trials,n_total,null_lambda,alt_lambda,censor_rate,accural=2,follow_up=1,events=c(50,75,100,125,150,175,200,225,250,275,300,325),recruit_times_prep){
  
  out_array <- array(0,dim=c(length(events)+1,4,n_trials,3))

  non_inf_lambda <- 1+((null_lambda/alt_lambda)-1)*(2/3)
  
  for(i in 1:n_trials){
    
    out_array[1:(length(events)+1),1:4,i,1] <- as.matrix(interim_score(
      get_trial_data(
        n_total=n_total,
        null_lambda=null_lambda,
        alt_lambda=alt_lambda,
        censor_rate=censor_rate,
        accural=accural,
        follow_up=follow_up,
        recruit_times_prep=recruit_times_prep
      ),
     events=events 
    ))
    
    out_array[1:(length(events)+1),1:4,i,2] <- as.matrix(interim_score(
      get_trial_data(
        n_total=n_total,
        null_lambda=null_lambda,
        alt_lambda=null_lambda,
        censor_rate=censor_rate,
        accural=accural,
        follow_up=follow_up,
        recruit_times_prep=recruit_times_prep
      ),
      events=events
    ))
    
    out_array[1:(length(events)+1),1:4,i,3] <- as.matrix(interim_score(
      get_trial_data(
        n_total=n_total,
        null_lambda=null_lambda,
        alt_lambda=non_inf_lambda,
        censor_rate=censor_rate,
        accural=accural,
        follow_up=follow_up,
        recruit_times_prep=recruit_times_prep
      ),
      events=events
    ))
  }
 
  invisible(out_array)
}

utility <- function(cut_offs,power_reduction=0.005,total_SS,accural=2,delay=1/3,recruit_times_prep){
  
  dim_cutoffs <- dim(cut_offs)
  
  l_events <- dim_cutoffs[1]-1
  n_trials <- dim_cutoffs[3]
  
  output <- data.frame(n_int_events=numeric(l_events),
                       cut_off=numeric(l_events),
                       power_non_binding=numeric(l_events),
                       power_binding=numeric(l_events),
                       time_under_null=numeric(l_events),
                       time_under_alt=numeric(l_events),
                       time_under_harm=numeric(l_events),
                       reject_under_harm=numeric(l_events),
                       expected_saved_under_harm=numeric(l_events),
                       expected_avoided_null=numeric(l_events),
                       EN_under_harm=numeric(l_events),
                       EN_under_null=numeric(l_events)
                       
                       )
  recruit_times <- rep((0:30)/12,times=recruit_times_prep)
  for(i in 1:l_events){
    
    curr_dat <- t(cut_offs[i,,,1])
    
    ##we only care about those that reject at final
    curr_dat_reduced <- curr_dat[cut_offs[l_events+1,3,,1]<=0.025,]
    
    curr_dat_reduced <- curr_dat_reduced[order(curr_dat_reduced[,3]),]
  
    power_reduction_full <- floor(power_reduction*n_trials)
    
    cut_off <- max(curr_dat_reduced[power_reduction_full+1,3]-0.00001,curr_dat_reduced[power_reduction_full,3])
    
    output$n_int_events[i] <- cut_offs[i,1,1,1]
    output$cut_off[i] <- cut_off
    output$power_non_binding[i] <- mean(cut_offs[l_events+1,3,,1]<=0.025)
    output$power_binding[i] <- output$power_non_binding[i]-power_reduction
    output$time_under_null[i] <- mean(cut_offs[i,2,,2])
    output$time_under_alt[i] <- mean(cut_offs[i,2,,1])
    output$time_under_harm[i] <- mean(cut_offs[i,2,,3])
    output$reject_under_harm[i] <- mean(cut_offs[i,3,,3] < cut_off)
    output$expected_saved_under_harm[i] <- output$reject_under_harm[i]*(sum(recruit_times > (output$time_under_harm[i]+ delay)))/2
    output$expected_avoided_null[i] <- output$cut_off[i]*(sum(recruit_times > (output$time_under_null[i]+ delay)))/2
    output$EN_under_harm[i] <- total_SS-2*output$expected_saved_under_harm[i]
    output$EN_under_null[i] <- total_SS-2*output$expected_avoided_null[i] 
  }
  
  return(output)
  
}



n_trials <- 20000
med_null <- med_to_rate(7)
med_alt <- med_to_rate(10)
SS <- 380

set.seed(111120252)
year_2_accural <- get_cut_offs(
  n_trials,
  SS,
  med_null,
  med_alt,
  censor_rate=0.00001,
  accural=2.5,
  follow_up=1,
  events=c(70,80,90,100,110,120,130,140),
  recruit_times_prep=recruit_times_prep
)

mean(year_2_accural[9,3,,1]<=0.025)
utility(year_2_accural,0.01,total_SS=SS,accural=2.5,delay=1/3,recruit_times_prep=recruit_times_prep)


  
power_2_year_accural <- mean(year_2_accural[9,3,,1]<0.025)
plot(density(year_2_accural[9,1,,1]),main="2 year accural",xlab="Number of Events")
text(x=330,y=0.05,labels=paste0("power~=",power_2_year_accural), col = "darkgreen")


