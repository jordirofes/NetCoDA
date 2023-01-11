test_that("FC contrast calculations & Module Tests Works", {
    mod_mat <- model.matrix(~ Groups + 0, test_pheno)
    colnames(mod_mat) <- unique(test_pheno$Groups)
    fc_manual <- fold_change_calc(prot_data, model_matrix = mod_mat, contrs = c("TestB - TestA"))
    fc_lm <- .fold_change_calc_lm(prot_data, model_matrix = mod_mat, contrs = c("TestB - TestA"))

    fc_manual_2 <- fold_change_calc(prot_data, model_matrix = mod_mat, contrs = c("TestB + TestA + TestB - TestC"))
    fc_lm_2 <- .fold_change_calc_lm(prot_data, model_matrix = mod_mat, contrs = c("TestB + TestA + TestB - TestC"))

    expect_true(all.equal(fc_lm[[1]][1], mean(as.numeric(prot_data[1,4:6])) - mean(as.numeric(prot_data[1,1:3]))))
    expect_true(all.equal(fc_lm_2[[1]][1], mean(as.numeric(prot_data[1,4:6])) + mean(as.numeric(prot_data[1,4:6])) + mean(as.numeric(prot_data[1,1:3])) - mean(as.numeric(prot_data[1,7:9]))))
    expect_true(all.equal(fc_manual, fc_lm))
    expect_false(all.equal(fc_manual_2, fc_lm_2))


    test_z <- .significance_test_z(test_fc = fc_manual[[1]][1:10],
                                     full_fc = fc_manual[[1]],
                                     test_length = length(fc_manual[[1]][1:10]),
                                     rand.seed = 123, nrep = 10, minProteins = 3)
    expect_equal(test_z$statistic, mean(fc_manual[[1]][1:10])/sd(fc_manual[[1]][1:10]))
})


test_that("Module Tests Work", {


})
