cat("R funciona correctamente\n")
print(1 + 1)

cat("\nCargando ggplot2\n")
library(ggplot2)

cat("ggplot2 OK\n")

cat("\nCargando Matrix\n")
library(Matrix)

cat("Matrix OK\n")

cat("\nVersiones:\n")
print(packageVersion("ggplot2"))
print(packageVersion("Matrix"))

cat("\n[DIAGNOSTICO] OK\n")
