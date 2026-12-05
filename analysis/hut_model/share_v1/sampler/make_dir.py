# make a variant with sigma pairs as total variance + Dirichlet share (exact for two N+(0,1) SDs)
import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a
    s = s.replace(a, b)
rep("  real<lower = 0> sigma_0;\n", "")
rep("  real<lower = 0> sigma_eps0;\n", "")
rep("  real<lower = 0> sigma_x;\n", "")
rep("  real<lower = 0> sigma_epsx;\n", "")
rep("  real<lower = 0> sigma_xi;                 // dual-AI arms",
    "  real<lower = 0> V_0;                      // sampler: sigma_0^2 + sigma_eps0^2\n"
    "  real<lower = 0, upper = 1> s_0;           // sampler: sigma_0^2 / V_0\n"
    "  real<lower = 0> V_x;                      // sampler: sigma_x^2 + sigma_epsx^2\n"
    "  real<lower = 0, upper = 1> s_x;           // sampler: sigma_x^2 / V_x\n"
    "  real<lower = 0> sigma_xi;                 // dual-AI arms")
rep("transformed parameters {\n",
    "transformed parameters {\n"
    "  // sampler: two N+(0, 1) SDs as total variance V ~ Gamma(1, 1/2) and share s ~ Beta(1/2, 1/2) (sigma^2 ~ chi^2_1,\n"
    "  // gamma-Dirichlet identity: the same prior)\n"
    "  real sigma_0 = sqrt(V_0 * s_0);\n  real sigma_eps0 = sqrt(V_0 * (1 - s_0));\n"
    "  real sigma_x = sqrt(V_x * s_x);\n  real sigma_epsx = sqrt(V_x * (1 - s_x));\n")
rep("  target += normal_lpdf(sigma_0 | 0, 1) + log(2);\n", "  target += exponential_lpdf(V_0 | 0.5) + beta_lpdf(s_0 | 0.5, 0.5);\n")
rep("  target += normal_lpdf(sigma_eps0 | 0, 1) + log(2);\n", "")
rep("  target += normal_lpdf(sigma_x | 0, 1) + log(2);\n", "  target += exponential_lpdf(V_x | 0.5) + beta_lpdf(s_x | 0.5, 0.5);\n")
rep("  target += normal_lpdf(sigma_epsx | 0, 1) + log(2);\n", "")
open(dst, "w").write(s)
