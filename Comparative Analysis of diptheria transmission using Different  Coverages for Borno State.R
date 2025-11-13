
library(deSolve)
#Define Differential Equation
Sirv_model <- function(t,state,parameters){
  S <- state["S"]
  I <- state["I"]
  R <- state["R"]
  V <- state["V"]
  
  
  beta <- parameters["beta"]
  gamma <- parameters["gamma"]
  lambda<- parameters["lambda"]
  mu <- parameters["mu"]
  delta<- parameters["delta"]
  Omega <- parameters["Omega"]
  alpha <- parameters["alpha"]
  r <- parameters["r"]
  N <- parameters["N"]
  
  # Differential Equations
  
  
  dS <- lambda+Omega*V -(1-alpha)*(beta * S * I / N) - mu * S - alpha*S*r
  dI <- (1-alpha)*beta * S * I / N - (gamma + delta + mu) * I
  dR <- gamma * I - mu * R
  dV <- alpha*S*r-Omega*V - mu *V
  
  
  # Return the rate of change
  list(c(dS, dI, dR, dV))
}


#Initial Conditions
##Initial Conditions (S(0),I(0),R(0),V(0))
Initial_state <- c(S=2204205,
                   I=56,
                   R=0,
                   V=229067)



#Parameters(beta and Gamma)
parameters <- c(beta=1.4,
                gamma=0.147,
                lambda=925,
                mu=0.0003656,
                delta=0.05,
                alpha=0.6525,
                Omega=0.00192,
                N=2433328,
                r=0.01452)

# Time Points
times <- seq(0, 52, by = 1)



# Solve the ODE using the ode function
solution <- ode(y = Initial_state, times = times, func = Sirv_model, parms = parameters)
solution

# Convert output to a data frame
solution_df <- as.data.frame(solution)
#Print result
print(solution_df)

#Plot the result
plot(solution_df$time,solution_df$S,type="l",col="blue",ylim=c(200,1400000),lwd=2,ylab="Population",xlab="Weeks",main="BORNO SIRV MODEL at 75% Penta Coverage")
lines(solution_df$time,solution_df$I,col="red", lwd=2)
lines(solution_df$time,solution_df$R,col="green",lwd=2)
lines(solution_df$time,solution_df$V,col="purple",lwd=2)
legend("right",legend=c("Susceptible","Infected","Recovered","Vaccinated"),col=c("blue","red","green","purple"),lty=1,cex=0.9,inset=c(0.05,0.05))





