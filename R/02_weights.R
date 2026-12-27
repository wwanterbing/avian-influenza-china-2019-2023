
# Graph summary with isolates retained in the vertex set.
graph_summary <- function() {
 e <- input("spatial_weights")
 rows <- lapply(unique(e$graph),function(g){
   a <- e[e$graph==g,]
   W <- matrix(0,length(code),length(code),dimnames=list(code,code))
   W[cbind(match(a$from_code,code),match(a$to_code,code))] <- as.numeric(a$weight)
   A <- W>0
   stopifnot(all(A==t(A)),all(diag(W)==0))
   degree <- rowSums(A)
   reach <- A
   diag(reach) <- TRUE
   for(i in seq_along(code)) reach <- reach | outer(reach[,i],reach[i,],"&")
   data.frame(graph=g,minimum=min(degree),maximum=max(degree),isolates=sum(degree==0),
              components=nrow(unique(reach)),edges=sum(A)/2)
 })
 out("spatial/weight_checks",do.call(rbind,rows))
}
