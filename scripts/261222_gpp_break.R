fit_break <- function(x, y, fit = lm(y ~ x)) {
    # Continuous broken stick. Search every interval within the original 10–90% bounds.
    bounds <- quantile(x, c(.1, .9))
    knots <- sort(unique(c(bounds, x[x > bounds[1] & x < bounds[2]])))
    model <- function(k) lm.fit(cbind(1, x, pmax(0, x-k)), y)
    loss <- function(k) sum(model(k)$residuals^2)
    candidates <- c(knots, vapply(seq_len(length(knots)-1), function(j)
      optimize(loss, knots[j:(j+1)], tol=1e-10)$minimum, numeric(1)))
    k <- candidates[which.min(vapply(candidates, loss, numeric(1)))]
    m <- model(k)
    b <- m$coefficients
    below <- x <= k
    segment_r2 <- function(idx) 1 - sum(m$residuals[idx]^2)/sum((y[idx]-mean(y[idx]))^2)
    slopes <- c(coef(fit)[2], b[2], b[2]+b[3])
    scores <- c(summary(fit)$r.squared, segment_r2(below), segment_r2(!below))
    list(k=k,b=b,below=below,slopes=slopes,scores=scores)
}
