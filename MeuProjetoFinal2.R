#Carregamento dos pacotes
library(edgeR)
library(FactoMineR)#PCA 
library(factoextra)#PCA vizualiza??o
library(openxlsx)#salvar em xlsx
library(AnnotationDbi)#"SYMBOL", "ENTREZID","ENSEMBL"
library(org.Bt.eg.db)#banco de dados Bos taurus

count <- read.table("C:/Users/nicol/OneDrive/R/Input/FeaturesCounts.txt", header = T)
#head(count[])

colnames(count[10])
group <- c(rep("DP", 7),  # amostras 33 a 40
           rep("DC", 7))  # amostras 41 a 48

#Limpar
countB <- count[, c(1, 7:ncol(count))]
colnames(countB) <- gsub(".*trimmed\\.([0-9]+).*", "S\\1", colnames(countB))
head(countB)

#---------CPM para normalizacao
y <- DGEList(counts = countB, group = group)
#CPM_1 <- cpm(y, prior.count=2)
#logCPM_1 <- cpm(y, log=T, prior.count=2)
#hist(logCPM_1)

#--CPM sem os genes de baixa expressao 
keep <- filterByExpr(y,group=group)
z<-y[keep,]
CPM<- cpm(z, prior.count=2)
logCPM<- cpm(z, log=T, prior.count=2)
hist(logCPM)
#head(logCPM)

nrow(z$counts)/nrow(y$counts) #verificar a propor??o do que foi "retirado"


#----------PCA com agrupamento por tratamento
countC <- t(logCPM) #transposta sem a coluna "genes"

PCA <- PCA(countC, scale.unit = T, ncp = 2, graph = FALSE)

fviz_pca_ind(PCA,
             geom.ind = c("point","text"),
             pointsize = 3,
             col.ind = group,   
             palette = c("#00AFBB", "#FC4E07"),
             legend.title = "Tratamento",
             addEllipses = F,
             mean.point = F)

#verificar como fica e: 
#remover outlier
outlier <- c("S40","S41")
countD <- countC[!rownames(countC) %in% outlier, ]

PCA_2 <- PCA(countD, scale.unit = T, ncp = 2, graph = F)

group_2 <- c(rep("DP", 6),  # 33 a 39
             rep("DC", 6))  # 42 a 48

png("PCA_29.png",14,10,"cm", res = 300) #abrir para salvar
fviz_pca_ind(PCA_2,
             geom.ind = c("point", "text"),
             pointsize = 5,
             labelsize = 4,
             repel = T,
             col.ind = group_2,   
             palette = c("#00AFBB", "#FC4E07"),
             legend.title = "Tratamento",
             addEllipses = F,
             mean.point = F)
dev.off() #fechar

#ajustar o DEGlist para ficar sem os ouliers 
head(z$sample,15)  #ver como está
samples_to_keep <- c(1:6, 9:14)
y <- z[, samples_to_keep] #ultimo DGElist foi o Z
head(y$samples,15) #ver como ficou
#----------CPM sem os outliers
CPM_2<- cpm(y, prior.count=2)
logCPM_2<- cpm(y, log=T, prior.count=2)

#png("CPM.png",10,10,"cm", res = 300) #abrir para salvar
hist(logCPM_2)
#dev.off() #fechar


#----------TMM (Trimmed Mean of M-values)
y <- calcNormFactors(y) 
y <- estimateDisp(y)

png("BCVplot_29.png",15,10,"cm", res = 300) #abrindo o dispositivo grafico
plotBCV(y) #o grafico (Biological Coefficient of Variation)
dev.off() #fechando o dispositivo gr?fico

#----------logFC, logCPM, F, Pvalor,FDR
design <- model.matrix(~group_2)
y <- glmQLFit(y, design = design)

##conferindo (numero de amostras de y tem que ser igual a de design)
#length(colnames(y$counts)) #n?mero de amostras em y
#nrow(design) #n?mero de linhas no design, cada linha ? uma amostra

#----------MDplot
test <- edgeR::glmQLFTest(y,coef=2)
result <- as.data.frame (topTags(test, n = nrow(y$counts)))

png("MDplot_29.png",15,12,"cm", res = 300)
plotMD(test, adjust.method = "none",p.value = 0.01)#VolcanoPlot dá 2 variáveis e esse dá 3
dev.off()


#----------Alinhar com o banco de dados

# Limpar IDs (remove sufixo ".x")
y_idclean <- sub("\\..*", "", y$genes$Geneid)
rownames(y) <- y_idclean  # garante que o objeto DGEList use IDs limpos
result_idclean <- sub("\\..*", "", result$Geneid)
#head(y_idclean)
#head(result_idclean)

# Anotação via org.Bt.eg.db
genes <- AnnotationDbi::select(keys = unique(y_idclean),
                               x = org.Bt.eg.db,
                               columns = c("SYMBOL", "ENTREZID","ENSEMBL"),
                               keytype = "ENSEMBL")

# Alinhar resultado com anotação
resultA <- genes[match(result_idclean, genes$ENSEMBL), ]
resultB <- cbind(resultA, result)

#----------Classificacao up e down
resultB$expression <- ifelse(
  resultB$PValue < 0.01 & resultB$logFC > 0.5, "up",
  ifelse(resultB$PValue < 0.01 & resultB$logFC < -0.5, "down", "stable")
)

head(resultB)
write.xlsx(resultB, file = "results.FeaturesCounts_29.xlsx")
#getwd()

##Se sair uma coluna a mais de ID, podemos remover:
#ResultB$geneid.clean <- NULL
#head(resultB)


#-----------MD plot com nomes

#--- Teste edgeR
test <- edgeR::glmQLFTest(y, coef = 2)
A <- test$table
A$gene_id <- rownames(A)

# Juntar tabela edgeR com anotação
A <- merge(A, resultB[, c("ENSEMBL", "SYMBOL")],
           by.x = "gene_id", by.y = "ENSEMBL", all.x = TRUE)

# Caso não tiver Symbol(nome do gene) ele usa o geneID
A$label <- ifelse(is.na(A$SYMBOL), A$gene_id, A$SYMBOL)

#--- Seleção top genes
up <- A$PValue < 0.01 & A$logFC > 0.5
down <- A$PValue < 0.01 & A$logFC < -0.5

top_up <- head(A[up, ][order(-A$logFC[up]), ], 5)
top_down <- head(A[down, ][order(A$logFC[down]), ], 5)

#---MD plot com labels
png(
  filename = "MDplot_29_nomes.png",  
  width = 7,    
  height = 5,    
  units = "in",
  res = 1000)

plotMD(test, col = "gray")
points(A$logCPM[up], A$logFC[up], col = "red", pch = 16)
points(A$logCPM[down], A$logFC[down], col = "blue", pch = 16)

text(top_up$logCPM, top_up$logFC, labels = top_up$label,
     pos = 4, col = "red", cex = 0.7)
text(top_down$logCPM, top_down$logFC, labels = top_down$label,
     pos = 4, col = "blue", cex = 0.7)

dev.off()


#Se quiser alterar eixo Y
y_lim <- c(min(res$logFC) - 4, max(res$logFC) + 2)
plotMD(test, adjust.method = "none", p.value = 0.01, ylim = y_lim)



