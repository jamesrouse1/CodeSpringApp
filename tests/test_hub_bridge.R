# Tests for R/hub_bridge.R (codespring-run), deep links and one-time open tickets.
# Usage: Rscript tests/test_hub_bridge.R [/path/to/CodeSpringLab]
# Nothing is submitted to Slurm: start() is exercised with a fake controller starter.

args <- commandArgs(trailingOnly = TRUE)
repo_root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), ".."), mustWork = TRUE)
lab_root <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(file.path(repo_root, "..", "CodeSpringLab"), mustWork = TRUE)
test_home <- tempfile("hub_bridge_home_")
dir.create(test_home)
mail_log <- file.path(test_home, "mail.log")
fake_mailer <- file.path(test_home, "fake_mail.sh")
writeLines(c("#!/bin/sh", paste0("{ echo \"ARGS: $*\"; cat; echo; } >> '", mail_log, "'")), fake_mailer)
Sys.chmod(fake_mailer, "0755")
# A queue that is always empty, so the wave tests don't depend on the tester's own Slurm jobs.
fake_bin <- file.path(test_home, "bin")
dir.create(fake_bin)
writeLines(c("#!/bin/sh", "exit 0"), file.path(fake_bin, "squeue"))
Sys.chmod(file.path(fake_bin, "squeue"), "0755")
# The fake controller starter only inspects the command. Supply the Linux-only
# launcher name on development hosts too.
writeLines(c("#!/bin/sh", "exit 0"), file.path(fake_bin, "setsid"))
Sys.chmod(file.path(fake_bin, "setsid"), "0755")
Sys.setenv(PATH = paste(fake_bin, Sys.getenv("PATH"), sep = ":"))
user_home <- normalizePath(path.expand("~"))
app_home_parent <- if (startsWith(repo_root, paste0(user_home, "/"))) repo_root else user_home
test_app_home <- tempfile(".codespringweb_hubtest-", tmpdir = app_home_parent)
Sys.setenv(CSL_CODESPRINGLAB_ROOT = lab_root, CSL_WEB_APP_ROOT = repo_root, CSL_WEB_HOME = test_app_home,
           CSL_RESULTS_ROOT = file.path(test_home, "results"), CSL_HUB_POLL_SECONDS = "1", CSL_HUB_MAX_SUBMIT = "5",
           CSL_HUB_MAILER = fake_mailer, CSL_HUB_REPORT_FILE_MB = "0.01")
on.exit(unlink(c(test_home, test_app_home), recursive = TRUE), add = TRUE)

app <- new.env(parent = globalenv())
old <- setwd(repo_root)
invisible(utils::capture.output(sys.source("app.R", envir = app)))
sys.source(file.path("R", "hub_bridge.R"), envir = app)
sys.source(file.path("R", "hub_peaks.R"), envir = app)
sys.source(file.path("R", "hub_report.R"), envir = app)
setwd(old)

assert <- function(value, message) if (!isTRUE(value)) stop("ASSERTION FAILED: ", message, call. = FALSE)
pass <- function(message) cat("ok -", message, "\n")

test_dir <- file.path(lab_root, "scripts_DoNotTouch", "test")
write_fastq_fixture <- function(design, directory) {
  dir.create(directory, recursive = TRUE)
  names <- unique(unlist(lapply(read.delim(design)$filename, app$split_fastq_path_list), use.names = FALSE))
  for (name in names) {
    connection <- gzfile(file.path(directory, name), "wt")
    writeLines(c("@fixture", "ACGT", "+", "IIII"), connection)
    close(connection)
  }
  normalizePath(directory)
}
design <- file.path(test_dir, "manifest", "design_matrix.txt")
fastq <- write_fastq_fixture(design, file.path(test_home, "rna_fastq"))
base_spec <- function(...) {
  spec <- list(pipeline = "rnaseq", project_name = "hubtest_rna", fastq_dirs = list(fastq), paired_end = TRUE,
               species = "mouse", design_matrix_path = design,
               deseq2 = list(column = "treatment", reference = "control", comparison = "treated"))
  changes <- list(...)
  for (key in names(changes)) spec[key] <- list(changes[[key]])  # replace whole fields (NULL removes)
  Filter(Negate(is.null), spec)
}

# ---- catalog ------------------------------------------------------------------------------------
cat_ <- app$hub_catalog()
assert(identical(cat_$pipelines[[1]]$id, "rnaseq") && isTRUE(cat_$pipelines[[1]]$runnable_from_hub), "RNA-seq is the runnable pipeline")
runnable <- vapply(cat_$pipelines, function(p) p$id, "")[vapply(cat_$pipelines, function(p) isTRUE(p$runnable_from_hub), logical(1))]
assert(identical(runnable, c("rnaseq", "atac", "chip")), "RNA-seq, ATAC and ChIP run from the Hub; the rest are app-only for now")
assert(identical(cat_$atac$default_adapter, "Nextera Transposase ATAC") && identical(cat_$chip$macs2$default_qvalue, "0.01"), "ATAC and ChIP use the app's defaults")
assert("mouse_gencodeM39" %in% vapply(cat_$rnaseq$references, `[[`, "", "genome_version"), "references come from the app's catalog")
assert(!"__custom__" %in% unlist(cat_$rnaseq$adapters_r1), "custom adapter sequences are not offered to the Hub")
for (kind in c("rnaseq", "atac", "chip")) {
  selected <- app$example_dataset_paths(if (kind == "rnaseq") "rna" else kind)
  assert(identical(cat_[[kind]]$example$fastq_dir, selected$fastq_dir), paste(kind, "example reads use the App's selected location"))
  assert(identical(cat_[[kind]]$example$design_matrix, file.path(selected$design_dir, "design_matrix.txt")),
         paste(kind, "example design uses the App's selected location"))
}
pass("catalog lists BSR pipelines and the app's own options")

# ---- check ----------------------------------------------------------------------------------------
ok <- app$hub_check_rnaseq(base_spec())
assert(isTRUE(ok$ok), paste("the RNA fixture passes:", paste(ok$errors, collapse = "; ")))
plan <- app$hub_plan(ok)
assert(identical(vapply(plan$steps, `[[`, "", "step"), c("Cutadapt", "FastQC", "STAR", "featureCounts", "DESeq2")), "plan has the BSR RNA-seq steps in order")
star <- plan$steps[[3]]
assert(identical(star$resources_per_job[["mem-per-cpu"]], "50G") && identical(star$resources_per_job[["cpus-per-task"]], "4"), "resources are read from CodeSpringLab's #SBATCH headers")
assert(identical(plan$results_dir, file.path(Sys.getenv("CSL_RESULTS_ROOT"), "by-pipeline", "rna", "hubtest_rna")),
       "results use the RNA project namespace")
legacy <- ok$project
legacy$results_root <- Sys.getenv("CSL_RESULTS_ROOT")
legacy$data_dir <- file.path(legacy$results_root, legacy$name, "data")
legacy$design_matrix_path <- file.path(legacy$data_dir, "manifest", "design_matrix.txt")
legacy_cfg <- app$write_project_config(legacy)
assert(!isTRUE(app$hub_check_rnaseq(base_spec())$ok), "an existing flat-layout RNA config also protects its project name")
unlink(legacy_cfg)
unlink(app$project_result_dir(legacy), recursive = TRUE)
pass("check accepts the example and plans CodeSpringLab's steps and resources")

refused <- function(spec, pattern, label) {
  res <- app$hub_check_rnaseq(spec)
  assert(!isTRUE(res$ok) && any(grepl(pattern, res$errors)), paste(label, "->", paste(res$errors, collapse = " | ")))
}
refused(base_spec(results_root = "/tmp"), "results_root can't be chosen", "caller can't choose the results folder")
refused(base_spec(project_name = "../x"), "project_name", "unsafe project names refused")
refused(base_spec(genome_version = "mm10"), "genome_version", "only catalog references")
refused(base_spec(species = "zebrafish"), "species", "only supported species")
refused(base_spec(trim = list(adapter_r1 = "AGATCGGAAGAGC")), "adapter_r1", "only adapter presets")
refused(base_spec(gsea = list(geneset = "my_sets.gmt")), "gsea.geneset", "only listed gene sets")
refused(base_spec(deseq2 = list(column = "treatment", reference = "control", comparison = "control")), "differ", "comparison must differ")
refused(base_spec(fastq_dirs = list("/nonexistent")), "FASTQ folders", "FASTQ folders must exist")
refused(base_spec(design_matrix_path = NULL, design = list(columns = list("sample", "treatment", "filename"),
  rows = list(list("a; rm -rf ~", "x", "control1_R1_001.fastq.gz,control1_R2_001.fastq.gz"), list("b", "y", "../../etc/passwd")))),
  "Sample names|not paths", "shell-unsafe sample names and paths refused")
refused(base_spec(design_matrix_path = NULL, design = list(columns = list("sample", "treatment", "filename"),
  rows = list(list("a", "x", "missing_R1.fq.gz,missing_R2.fq.gz"), list("b", "x", "control1_R1_001.fastq.gz,control1_R2_001.fastq.gz"))), deseq2 = NULL),
  "aren't in the FASTQ folders", "every read file must exist")
refused(base_spec(gsea = list(genesets = list("MSigDB_Hallmark_2020", "my_sets.gmt"))), "gsea.genesets", "every gene set must be listed")
refused(base_spec(gsea = list(genesets = as.list(head(app$GSEAPY_GENESET_OPTIONS, 7)))), "At most 6 gene sets", "gene sets are capped")
refused(base_spec(quantifiers = list("salmon")), "quantifiers", "only RSEM and Kallisto")
refused(base_spec(run_mode = "fast"), "run_mode", "only all or step")
pass("check refuses anything outside the BSR pipeline's options")

# ---- spec version 2: several gene sets, RSEM/Kallisto, one step at a time ------------------------
v2 <- app$hub_check_rnaseq(base_spec(project_name = "hubtest_v2", gsea = list(genesets = list("MSigDB_Hallmark_2020", "Reactome_Pathways_2024")),
                                     quantifiers = list("rsem", "kallisto"), run_mode = "step"))
assert(isTRUE(v2$ok), paste("v2 options accepted:", paste(v2$errors, collapse = "; ")))
plan2 <- app$hub_plan(v2)
assert(identical(vapply(plan2$steps, `[[`, "", "step"), c("Cutadapt", "FastQC", "STAR", "featureCounts", "DESeq2", "GSEA", "RSEM", "Kallisto")), "extra quantification runs at the end")
assert(plan2$steps[[6]]$jobs == 2L && grepl("Reactome", plan2$steps[[6]]$what), "one GSEA job per gene set")
assert(identical(plan2$run_mode, "step"), "plan shows the run mode")
none <- app$hub_check_rnaseq(base_spec(project_name = "hubtest_none", quantifiers = list("none"), gsea = list(geneset = "MSigDB_Hallmark_2020")))
assert(isTRUE(none$ok) && !length(none$quantifiers) && identical(app$hub_gsea_sets(none$gsea), "MSigDB_Hallmark_2020"), "'none' and the v1 single gene set still work")
pass("several gene sets, RSEM/Kallisto and run mode are checked and planned")

# ---- start (fake controller), status, resume ---------------------------------------------------
started_commands <- character(0)
starter <- function(command) { started_commands <<- c(started_commands, command); "4194399" }
res <- app$hub_start(base_spec(), starter = starter)
assert(isTRUE(res$ok) && identical(res$controller_pid, "4194399"), "start launches one controller")
assert(grepl("codespring-run' drive", started_commands[[1]], fixed = TRUE) && grepl("setsid", started_commands[[1]]), "controller is the detached runner")
p <- app$discover_projects()[[res$project_id]]
assert(!is.null(p), "project appears in the user's CodeSpringApp project list")
assert(file.exists(file.path(p$data_dir, "manifest", "design_matrix.txt")), "design copied into the project")
again <- app$hub_check_rnaseq(base_spec())
assert(!isTRUE(again$ok) && grepl("already exists", again$errors), "an existing project is never overwritten")
st <- app$hub_status(res$project_id)
assert(identical(st$state, "stopped"), "a controller that isn't running is reported as stopped")
resumed <- app$hub_resume(res$project_id, starter = starter)
assert(isTRUE(resumed$ok) && length(started_commands) == 2, "a stopped run can be resumed")
failing <- app$hub_start(base_spec(project_name = "hubtest_fail"), starter = function(command) "no pid")
assert(!isTRUE(failing$ok) && !dir.exists(file.path(Sys.getenv("CSL_RESULTS_ROOT"), "by-pipeline", "rna", "hubtest_fail")), "a failed start leaves nothing behind")
pass("start, status and resume")

# ---- one step at a time: the controller pauses after each step (fake submitters, no Slurm) -------
submitted <- character(0)
for (fn in c("submit_cutadapt_jobs", "submit_fastqc_jobs", "submit_star_jobs", "submit_featurecounts_jobs", "submit_deseq2_job",
             "submit_gseapy_job", "submit_rsem_jobs", "submit_kallisto_jobs")) {
  local({ name <- fn; assign(name, function(...) { submitted <<- c(submitted, name); "Submitted batch job 1" }, envir = app) })
}
real_run_step <- app$hub_run_step  # no waiting for Slurm here: each step just submits
assign("hub_run_step", function(p, name, entry, spec) { entry$run(app$project_samples(p)); list(ok = TRUE) }, envir = app)
stepped <- app$hub_start(base_spec(project_name = "hubtest_step", run_mode = "step", gsea = list(genesets = list("MSigDB_Hallmark_2020", "KEGG_2021_Human"))), starter = starter)
assert(isTRUE(stepped$ok), paste("step-mode run starts:", paste(stepped$errors, collapse = "; ")))
spec_path <- file.path(stepped$results_dir, "log", "codespring_hub_spec.json")
app$hub_drive(spec_path)
st <- app$hub_status(stepped$project_id)
assert(identical(st$state, "paused") && identical(st$paused_after, "Cutadapt") && identical(submitted, "submit_cutadapt_jobs"), "pauses after the first step")
refused_resume <- app$hub_resume(stepped$project_id, starter = starter)
assert(!isTRUE(refused_resume$ok), "a paused run is continued, not resumed")
cont <- app$hub_continue(stepped$project_id, starter = starter)
assert(isTRUE(cont$ok) && identical(cont$next_step, "FastQC"), "continue names the next step")
app$hub_drive(spec_path)
st <- app$hub_status(stepped$project_id)
assert(identical(st$paused_after, "FastQC") && identical(tail(submitted, 1), "submit_fastqc_jobs"), "...and runs only that step")
for (i in 1:4) { app$hub_continue(stepped$project_id, starter = starter); app$hub_drive(spec_path) }
st <- app$hub_status(stepped$project_id)
assert(identical(st$state, "complete"), "the last step finishes the run instead of pausing")
assert(sum(submitted == "submit_gseapy_job") == 2L, "GSEA submits one job per gene set")
assert(!isTRUE(app$hub_continue(stepped$project_id, starter = starter)$ok), "a finished run can't be continued")
assign("hub_run_step", real_run_step, envir = app)
pass("one step at a time: pause, continue, finish")

# ---- deep links and one-time tickets ----------------------------------------------------------
target <- app$deep_link_target(paste0("?token=x&project=", res$project_id, "&view=results"))
assert(!is.null(target) && identical(target$tab, "Results Explorer"), "deep link opens the Results Explorer")
assert(is.null(app$deep_link_target("?project=rna/not_mine")), "deep links only open the user's own projects")
assert(identical(app$deep_link_target(paste0("?project=", res$project_id, "&view=../../x"))$tab, "Results Explorer"), "unknown views fall back safely")

tickets <- file.path(Sys.getenv("CSL_WEB_HOME"), "open_tickets")
dir.create(tickets, recursive = TRUE, showWarnings = FALSE)
new_ticket <- function(ttl = 60) {
  t <- paste(sample(c(letters, LETTERS, 0:9, "_", "-"), 43, TRUE), collapse = "")
  writeLines(as.character(as.numeric(Sys.time()) + ttl), file.path(tickets, t))
  t
}
# Requests to the page as httpuv hands them to ui(): with a private access token configured.
app$ACCESS_TOKEN <- strrep("ab", 32)
page <- function(query = "", cookie = "") app$ui(list(QUERY_STRING = query, HTTP_COOKIE = cookie, PATH_INFO = "/"))
is_main <- function(x) identical(x, app$MAIN_UI)
is_denied <- function(x) !inherits(x, "httpResponse") && !is_main(x) && grepl("Access denied", as.character(x))

assert(is_main(page(paste0("?token=", app$ACCESS_TOKEN))), "the launcher's private URL still opens the app")
assert(is_denied(page("")) && is_denied(page("?token=wrong")), "no token, no access")

# A Hub link: http://localhost:PORT/?project=...&view=...#ticket=... The #fragment never reaches the
# server, so a prefetch only gets the opening page and the ticket is untouched.
ticket <- new_ticket()
first <- page(paste0("?project=", res$project_id, "&view=progress"))
assert(is_denied(first) && grepl("location.hash", as.character(first), fixed = TRUE), "a #ticket link first gets the page that moves the ticket into the address")
assert(file.exists(file.path(tickets, ticket)), "...and a prefetch doesn't use the ticket up")

# The page's script reloads with ?ticket=...: spent once, answered with a redirect that sets the key.
swap <- page(paste0("?project=", res$project_id, "&view=progress&ticket=", ticket))
assert(inherits(swap, "httpResponse") && swap$status == 302, "a fresh ticket is swapped (redirect)")
assert(identical(swap$headers$Location, paste0("/?project=", utils::URLencode(res$project_id, reserved = TRUE), "&view=progress")), "the redirect keeps project/view and drops the ticket")
set_cookie <- swap$headers$`Set-Cookie`
assert(grepl("HttpOnly", set_cookie) && grepl("SameSite=Lax", set_cookie) && startsWith(set_cookie, app$BROWSER_KEY_COOKIE), "the key is an HttpOnly cookie named for this user")
assert(grepl("Max-Age=2592000", set_cookie, fixed = TRUE), "the cookie outlasts closing the browser (30 days)")
key_file <- app$browser_key_file()
assert(file.exists(key_file) && identical(as.character(file.info(key_file)$mode), "600"), "the key is saved in the person's own 600 file")
assert(!file.exists(file.path(tickets, ticket)) && !length(list.files(tickets, pattern = "spent")), "the ticket file is gone")
cookie <- sub(";.*$", "", set_cookie)
assert(is_main(page(paste0("?project=", res$project_id, "&view=progress"), cookie)), "with the key the page opens")
assert(is_main(page("", paste0("other=1; ", cookie))) && app$access_token_valid("", cookie), "reloads and live sessions (reconnects) work with the key")
assert(is_denied(page(paste0("?ticket=", ticket))), "a used ticket is refused in a fresh browser")
assert(is_denied(page("", paste0(app$BROWSER_KEY_COOKIE, "=", strrep("0", 64)))), "a made-up key is refused")
assert(is_denied(page("", paste0("csa_key_someone_else=", sub("^[^=]*=", "", cookie)))), "the key under another cookie name is refused")
# Like the portal's saved secret: a restarted app (same saved key) still lets this browser in, and a
# second link hands out the same key, so other open tabs keep working.
again <- page(paste0("?ticket=", new_ticket()))
assert(identical(sub(";.*$", "", again$headers$`Set-Cookie`), cookie), "a second link gives the same saved key")
restarted <- new.env(parent = app)
restarted$APP_RUNTIME <- new.env(parent = emptyenv())
assert(isTRUE(eval(quote(browser_key_valid(cookie)), restarted)), "the key survives an app restart")
writeLines("not-a-key", key_file)
assert(is_denied(page("", cookie)), "a damaged key file lets nobody in")
unlink(key_file)
assert(is_denied(page("", cookie)), "deleting the key file signs browsers out")
fresh <- page(paste0("?ticket=", new_ticket()))
assert(!identical(sub(";.*$", "", fresh$headers$`Set-Cookie`), cookie) && file.exists(key_file), "the next link makes a new key")
assert(is_denied(page(paste0("?ticket=", new_ticket(-1)))), "an expired ticket is refused")
assert(is_denied(page("?ticket=../../etc/passwd")) && !app$consume_open_ticket("../../etc/passwd"), "ticket names are validated")
app$ACCESS_TOKEN <- ""
pass("deep links and one-time tickets")

# ---- managed shared install ------------------------------------------------------------------
suite <- tempfile("suite_"); dir.create(file.path(suite, "CodeSpringLab", "scripts_DoNotTouch"), recursive = TRUE)
assert(!app$is_managed_install(file.path(suite, "CodeSpringLab")), "unmarked folders are not managed installs")
file.create(file.path(suite, "CODESPRING_MANAGED_INSTALL"))
assert(app$is_managed_install(file.path(suite, "CodeSpringLab")), "the marker file identifies a managed install")
unlink(suite, recursive = TRUE)
pass("managed install marker")

# ---- optional steps, modes, notifications: planning ----------------------------------------------
cat2 <- app$hub_catalog()$rnaseq
assert(setequal(names(cat2$quantifiers), c("kallisto", "rsem")), "the catalog offers the app's own RSEM and Kallisto")
assert(identical(cat2$batching$max_jobs_at_once, 5L), "the Slurm job limit is read (here from CSL_HUB_MAX_SUBMIT)")
refused(base_spec(project_name = "hubtest_opt", notify = list(email = TRUE, to = "someone@else.org")), "own address", "emails can't go to another address")
refused(base_spec(project_name = "hubtest_opt", notify = list(email = TRUE, every_hours = 0.1)), "every_hours", "no email storms")
chk <- app$hub_check_rnaseq(base_spec(project_name = "hubtest_opt", quantifiers = list("rsem", "kallisto"), run_mode = "step",
                                      notify = list(email = TRUE, every_hours = 6)))
assert(isTRUE(chk$ok), paste(chk$errors, collapse = "; "))
pl <- app$hub_plan(chk)
assert(identical(pl$run_mode, "step") && identical(pl$notify$email_to, app$hub_email_address()), "plan shows the run mode and the person's own email")
assert(grepl("waves of at most 3", pl$batching$note), "plan explains the waves (limit 5 minus 2 kept free)")
pass("email choices and waves are checked and planned")

# ---- waves under the Slurm limit ---------------------------------------------------------------
waves <- list()
fake_entry <- list(run = function(s) { waves[[length(waves) + 1]] <<- s; "Submitted batch job 1" }, done = function() TRUE)
rs <- app$hub_run_step(p, "FastQC", fake_entry, list(notify = list(email = FALSE)))
assert(isTRUE(rs$ok), "a step completes")
assert(identical(lengths(waves), c(3L, 3L)) && setequal(unlist(waves), app$project_samples(p)), "six samples go out as two waves of three")
pass("per-sample jobs are submitted in waves")

# ---- pausing, continuing, adding and skipping steps ----------------------------------------------
raw <- app$hub_read_json(app$hub_status_path(p))
raw$state <- "paused"; raw$paused_after <- "FastQC"; raw$next_step <- "STAR"
for (i in seq_along(raw$steps)) raw$steps[[i]]$state <- if (raw$steps[[i]]$step %in% c("Cutadapt", "FastQC")) "complete" else "waiting"
app$hub_write_json(raw, app$hub_status_path(p))
st <- app$hub_status(res$project_id)
assert(identical(st$state, "paused") && any(grepl("continue", st$next_actions)), "a paused run says what can be done next")
bad <- app$hub_continue(res$project_id, add = "salmon")
assert(!isTRUE(bad$ok) && grepl("quantifiers must be", bad$errors), "can't add an unknown step")
bad <- app$hub_continue(res$project_id, skip = "STAR")
assert(!isTRUE(bad$ok) && grepl("can be skipped", bad$errors), "required steps can't be skipped")
n_started <- length(started_commands)
cont <- app$hub_continue(res$project_id, add = c("kallisto", "rsem"), run_mode = "all", starter = starter)
assert(isTRUE(cont$ok) && length(started_commands) == n_started + 1, "continuing relaunches the controller")
order_now <- vapply(cont$steps, `[[`, "", "step")
assert(identical(order_now, c("Cutadapt", "FastQC", "STAR", "featureCounts", "DESeq2", "RSEM", "Kallisto")), "added steps take their place in BSR's order (at the end)")
assert(identical(cont$next_step, "STAR"), "continue names the next step")
spec_now <- app$hub_read_json(app$hub_spec_path(p))
assert(identical(spec_now$run_mode, "all") && identical(unlist(spec_now$quantifiers), c("rsem", "kallisto")), "the stored request records the change")
again <- app$hub_continue(res$project_id, add = "kallisto")
assert(!isTRUE(again$ok) && grepl("Only a paused run", again$errors), "a running (queued) run can't be continued twice")
pass("pause, continue, add and skip")

# ---- cancelling ------------------------------------------------------------------------------------
cx <- app$hub_cancel(res$project_id)
assert(isTRUE(cx$ok) && identical(cx$state, "cancelled"), "a run can be cancelled")
assert(identical(app$hub_status(res$project_id)$state, "cancelled"), "status says cancelled")
assert(!isTRUE(app$hub_cancel(res$project_id)$ok), "cancelling twice is refused")
assert(any(grepl("resume", app$hub_status(res$project_id)$next_actions)), "a cancelled run can be resumed")
assert(isTRUE(app$hub_resume(res$project_id, starter = starter)$ok) && !file.exists(app$hub_cancel_flag(p)), "resuming clears the cancel request")
pass("cancel and resume")

# ---- QC read from each tool's own report --------------------------------------------------------
s1 <- app$project_samples(p)[[1]]
star_dir <- file.path(p$data_dir, "star", s1); dir.create(star_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c("                          Number of input reads |\t1000000", "                   Uniquely mapped reads % |\t91.50%",
             "        % of reads mapped to multiple loci |\t4.20%", "                 % of reads unmapped: too short |\t3.10%"),
           file.path(star_dir, paste0(s1, "Log.final.out")))
fq_dir <- file.path(p$data_dir, "fastqc_cutadapt"); dir.create(fq_dir, recursive = TRUE, showWarnings = FALSE)
pairs <- app$sample_fastq_pairs(p, TRUE)
r1 <- basename(app$split_fastq_path_list(pairs$r1[pairs$sample == s1])[1])
inner_name <- sub(app$fastq_suffix_regex, "_fastqc", r1, ignore.case = TRUE)
zroot <- tempfile("fq_"); dir.create(file.path(zroot, inner_name), recursive = TRUE)
writeLines(c(paste("PASS", "Basic Statistics", r1, sep = "\t"), paste("FAIL", "Per base sequence content", r1, sep = "\t"),
             paste("WARN", "Sequence Duplication Levels", r1, sep = "\t")), file.path(zroot, inner_name, "summary.txt"))
old_wd <- setwd(zroot); utils::zip(file.path(fq_dir, paste0(inner_name, ".zip")), file.path(inner_name, "summary.txt"), flags = "-q"); setwd(old_wd)
qc <- app$hub_qc(res$project_id)
c1 <- Filter(function(r) identical(r$sample, s1), qc$samples)[[1]]
assert(identical(c1$star$uniquely_mapped_pct, 91.5) && identical(c1$star$input_reads, 1e6), "STAR numbers come from Log.final.out")
assert(identical(c1$fastqc$fail, 1L) && identical(as.character(c1$fastqc$failed_modules), "Per base sequence content"), "FastQC's own FAIL flags are read from its zip")
assert(any(grepl(s1, qc$summary$fastqc$samples_with_a_fail)) && grepl("91.5%", qc$summary$star$uniquely_mapped), "the summary names failing samples and ranges")
only_star <- app$hub_qc(res$project_id, "STAR")$samples
assert(all(vapply(only_star, function(r) is.null(r$fastqc), logical(1))) && !is.null(Filter(function(r) identical(r$sample, s1), only_star)[[1]]$star), "one step's QC can be asked for")
pass("QC from FastQC zips and STAR logs")

# ---- emails: only if asked, only to the person ---------------------------------------------------
unlink(mail_log)
app$hub_notify(p, list(notify = list(email = FALSE)), "test", "body")
assert(!file.exists(mail_log), "no email unless the person asked for it")
app$hub_notify(p, list(notify = list(email = TRUE, every_hours = 0)), "STAR finished", app$hub_status_text(p))
sent <- readLines(mail_log)
assert(any(grepl(app$hub_email_address(), sent, fixed = TRUE)) && any(grepl("STAR finished", sent)), "email goes to the person's own address")
assert(endsWith(app$hub_email_address(), "@cshl.edu"), "address is the person's CSHL account")
pass("optional email updates")

# ---- review fixes: no signals to reused pids, nothing from the status file reaches a shell ----------
spec_file <- app$hub_spec_path(p)
assert(!app$hub_controller_alive(list(controller_pid = as.character(Sys.getpid()), controller_host = Sys.info()[["nodename"]]), spec_file),
       "a live process that isn't this run's controller is never treated as it (pid reuse)")
assert(!app$hub_controller_alive(list(controller_pid = "1; touch /tmp/x", controller_host = Sys.info()[["nodename"]]), spec_file), "non-numeric pids are refused")
raw <- app$hub_read_json(app$hub_status_path(p))
canary <- file.path(test_home, "injected")
raw$state <- "running"; raw$controller_pid <- paste0("1; touch ", canary); raw$controller_host <- Sys.info()[["nodename"]]
app$hub_write_json(raw, app$hub_status_path(p))
st <- app$hub_status(res$project_id)
assert(!file.exists(canary) && identical(st$state, "stopped"), "a tampered controller_pid runs nothing and the run shows as stopped")
cx <- app$hub_cancel(res$project_id)
assert(isTRUE(cx$ok) && identical(cx$controller, "not running") && is.null(app$hub_read_json(app$hub_status_path(p))$controller_pid),
       "cancel signals nothing it can't verify, and forgets the pid")
pass("cancel can't hit reused pids; status file can't inject commands")

# ---- the post-run report packet ------------------------------------------------------------------
de <- file.path(p$data_dir, "deseq2")
dir.create(de, recursive = TRUE, showWarnings = FALSE)
cmp <- "treated_vs_control(ref)"
writeLines(c("baseMean\tlog2FoldChange\tlfcSE\tpvalue\tpadj", "GeneUp\t100\t2\t0.1\t1e-10\t1e-8",
             "<script>alert(1)</script>\t50\t-1.5\t0.1\t1e-6\t1e-4"), file.path(de, paste0("DEG_fdr0.05_", cmp, ".txt")))
writeLines(c("baseMean\tlog2FoldChange\tlfcSE\tpvalue\tpadj", "GeneUp\t100\t2\t0.1\t1e-10\t1e-8"), file.path(de, paste0("DEG_", cmp, ".txt")))
writeLines(rep(paste(rep("123.456", 40), collapse = "\t"), 200), file.path(de, paste0("normalized_counts_", cmp, ".txt")))  # > the 10 KB test cap
grDevices::png(file.path(de, paste0("volcano_", cmp, ".png")), width = 200, height = 200); plot(1:3); invisible(grDevices::dev.off())
rep_ <- app$hub_report(res$project_id)
html <- paste(readLines(rep_$report, warn = FALSE), collapse = "\n")
assert(isTRUE(rep_$ok) && file.exists(rep_$report) && startsWith(rep_$report, app$project_result_dir(p)), "the report is written inside the run's own results folder")
assert(identical(rep_$deg_summary[[cmp]], list(significant = 2L, up = 1L, down = 1L)), "DEG counts are read from DESeq2's own FDR list")
assert(grepl("data:image/png;base64,", html, fixed = TRUE) && grepl("Download PNG", html, fixed = TRUE), "plots are embedded with a download link")
assert(grepl(paste0("download=\"DEG_fdr0.05_", cmp, ".txt\""), html, fixed = TRUE), "the DEG list is downloadable from the page")
assert(any(vapply(rep_$left_out, function(x) startsWith(x$label, "normalized_counts_"), logical(1))) && !grepl("download=\"normalized_counts_", html, fixed = TRUE),
       "files over the size cap are listed with their path, not embedded")
assert(!grepl("<script>alert", html, fixed = TRUE) && grepl("&lt;script&gt;alert", html, fixed = TRUE), "text from result files is HTML-escaped")
assert(!grepl("base64,[A-Za-z0-9+/=]*\n", html), "embedded data has no line breaks")
assert(grepl("hasn't finished", html, fixed = TRUE), "a report made mid-run says so")
assert(identical(app$hub_status(res$project_id)$report, rep_$report), "status points to the report")
pass("report packet: app plots and small files embedded, big ones listed, text escaped")

# ---- ATAC-seq and ChIP-seq ---------------------------------------------------------------------------
atac_design <- file.path(test_dir, "manifest_atac", "design_matrix.txt")
chip_design <- file.path(test_dir, "manifest_chip", "design_matrix.txt")
peak_reads <- list(atac = write_fastq_fixture(atac_design, file.path(test_home, "atac_fastq")),
                   chip = write_fastq_fixture(chip_design, file.path(test_home, "chip_fastq")))
peak_spec <- function(kind, ...) {
  spec <- list(pipeline = kind, project_name = paste0("hubtest_", kind), fastq_dirs = list(peak_reads[[kind]]),
               paired_end = identical(kind, "atac"), species = "mouse",
               design_matrix_path = file.path(test_dir, paste0("manifest_", kind), "design_matrix.txt"),
               diffbind = if (identical(kind, "atac")) list(column = "condition", reference = "day1", comparison = "day3")
                          else list(column = "condition", reference = "control", comparison = "siGATA"))
  changes <- list(...)
  for (key in names(changes)) spec[key] <- list(changes[[key]])
  Filter(Negate(is.null), spec)
}
atac <- app$hub_check(peak_spec("atac"))
assert(isTRUE(atac$ok), paste("ATAC example accepted:", paste(atac$errors, collapse = "; ")))
ap <- app$hub_plan(atac)
assert(identical(vapply(ap$steps, `[[`, "", "step"), c("Cutadapt", "FastQC", "Bowtie2", "MACS2 Peaks", "Differential Peaks")), "ATAC runs the app's steps in order")
assert(grepl("Nextera", ap$steps[[1]]$what) && grepl("q 0.05", ap$steps[[4]]$what), "ATAC uses the app's defaults (Nextera adapters, MACS2 q 0.05)")
chip <- app$hub_check(peak_spec("chip"))
assert(isTRUE(chip$ok), paste("ChIP example accepted:", paste(chip$errors, collapse = "; ")))
cp <- app$hub_plan(chip)
assert(identical(vapply(cp$steps, `[[`, "", "step"), c("Cutadapt", "FastQC", "Bowtie2", "MACS2 Peaks", "Differential Peaks", "Peak Annotation")), "ChIP adds HOMER annotation")
assert(cp$steps[[4]]$jobs == 4L && identical(cp$roles, list(chip = 4L, input = 1L)), "ChIP MACS2 runs per target, against the matched input")
refusedp <- function(spec, pattern, label) { r <- app$hub_check(spec); assert(!isTRUE(r$ok) && any(grepl(pattern, r$errors)), paste(label, "->", paste(r$errors, collapse = " | "))) }
refusedp(peak_spec("atac", paired_end = FALSE), "paired-end", "ATAC needs paired-end reads")
refusedp(peak_spec("atac", macs2 = list(qvalue = 5)), "qvalue", "MACS2 q-value must be in (0, 1]")
refusedp(peak_spec("chip", macs2 = list(peak_type = "wide")), "peak_type", "only narrow or broad peaks")
refusedp(peak_spec("atac", diffbind = list(column = "condition", reference = "day1", comparison = "day9")), "diffbind", "DiffBind groups must exist")
bad_ctrl <- file.path(test_home, "chip_bad_design.txt")
d <- utils::read.delim(file.path(test_dir, "manifest_chip", "design_matrix.txt"), colClasses = "character", check.names = FALSE)
d$control_sample[1] <- "siGATA_rep2"; utils::write.table(d, bad_ctrl, sep = "\t", quote = FALSE, row.names = FALSE)
refusedp(peak_spec("chip", design_matrix_path = bad_ctrl), "control_sample must name an input", "a target's control must be an input row")
refusedp(peak_spec("cutrun"), "Only these pipelines", "other pipelines stay in the app")
pass("ATAC and ChIP are checked and planned with the app's steps and defaults")

# A step-by-step ChIP run with stand-in submitters: every step calls the app's own function, MACS2 only for targets.
calls <- list()
for (fn in c("submit_cutadapt_jobs", "submit_fastqc_jobs", "submit_chip_bowtie2_jobs", "submit_chip_macs2_jobs", "submit_chip_diffbind_job", "submit_peak_annotation_job")) {
  local({ name <- fn; assign(name, function(...) { a <- list(...); calls[[length(calls) + 1]] <<- list(fn = name, samples = a[["samples"]] %||% (if (length(a) >= 4) a[[length(a)]] else NULL)); "Submitted batch job 1" }, envir = app) })
}
real_run_step2 <- app$hub_run_step
assign("hub_run_step", function(p, name, entry, spec) { s <- if (is.function(entry$samples)) entry$samples() else app$project_samples(p); entry$run(s); list(ok = TRUE) }, envir = app)
cs <- app$hub_start(peak_spec("chip", project_name = "hubtest_chip_run", run_mode = "step"), starter = starter)
assert(isTRUE(cs$ok), paste("ChIP run starts:", paste(cs$errors, collapse = "; ")))
chip_spec <- file.path(cs$results_dir, "log", "codespring_hub_spec.json")
for (i in 1:6) { if (i > 1) app$hub_continue(cs$project_id, starter = starter); app$hub_drive(chip_spec) }
assert(identical(app$hub_status(cs$project_id)$state, "complete"), "the ChIP run completes step by step")
fns <- vapply(calls, `[[`, "", "fn")
assert(identical(fns, c("submit_cutadapt_jobs", "submit_fastqc_jobs", "submit_chip_bowtie2_jobs", "submit_chip_macs2_jobs", "submit_chip_diffbind_job", "submit_peak_annotation_job")), "each ChIP step calls the app's own submit function, in order")
macs <- calls[[which(fns == "submit_chip_macs2_jobs")]]$samples
assert(!"input" %in% macs && length(macs) == 4L, "MACS2 is submitted for the four targets, not the input")
assign("hub_run_step", real_run_step2, envir = app)
pass("a ChIP run goes step by step through the app's own submitters")

# QC and report from the tools' own outputs.
cp2 <- app$hub_project(cs$project_id)
for (smp in c("siGATA_rep1", "input")) {
  dir.create(file.path(cp2$data_dir, "bowtie2", smp), recursive = TRUE, showWarnings = FALSE)
  writeLines(c("sample\t" , paste0("mapped_reads\t", 1000000), paste0("deduplicated_reads\t", 800000)), file.path(cp2$data_dir, "bowtie2", smp, paste0(smp, "_alignment_summary.txt")))
}
dir.create(file.path(cp2$data_dir, "macs2", "siGATA_rep1"), recursive = TRUE, showWarnings = FALSE)
writeLines("peak_count\t12345", file.path(cp2$data_dir, "macs2", "siGATA_rep1", "siGATA_rep1_macs2_summary.txt"))
q <- app$hub_qc(cs$project_id)
row <- Filter(function(r) identical(r$sample, "siGATA_rep1"), q$samples)[[1]]
assert(identical(row$bowtie2$kept_after_dedup_pct, 80) && identical(row$macs2$peaks, 12345) && identical(row$role, "chip"), "QC reads Bowtie2's and MACS2's own summaries")
inp <- Filter(function(r) identical(r$sample, "input"), q$samples)[[1]]
assert(is.null(inp$macs2) && identical(inp$role, "input"), "inputs have no peaks of their own")
assert(grepl("12,345", q$summary$macs2$peaks_per_sample), "the summary gives peaks per sample")
db <- file.path(cp2$data_dir, "diffbind", "siGATA_vs_control")
dir.create(db, recursive = TRUE, showWarnings = FALSE)
grDevices::png(file.path(db, "diffbind_volcano_byDiffPeaks.png"), width = 200, height = 200); plot(1:3); invisible(grDevices::dev.off())
writeLines(c("seqnames\tstart\tend\twidth\tstrand\tConc\tFold\tp.value\tFDR", "chr1\t100\t300\t201\t*\t5\t2.1\t1e-6\t1e-4", "chr2\t500\t700\t201\t*\t4\t-1.5\t1e-5\t1e-3"),
           file.path(db, "DifferentialPeaks_siGATA_vs_control.txt"))
rp <- app$hub_report(cs$project_id)
html <- paste(readLines(rp$report, warn = FALSE), collapse = "\n")
assert(identical(rp$peak_summary$siGATA_vs_control, list(differential_peaks = 2L, gained = 1L, lost = 1L)), "DiffBind counts come from its own table")
assert(grepl("bulk ChIP-seq run report", html) && grepl("Differential peaks (DiffBind)", html, fixed = TRUE) && !grepl("Differential expression (DESeq2)", html, fixed = TRUE), "the report is a ChIP report, without RNA-seq sections")
assert(grepl("MACS2 peaks", html) && grepl("diffbind_volcano_byDiffPeaks.png", html, fixed = TRUE), "peaks QC and DiffBind's plots are in the report")
pass("ATAC/ChIP QC and report come from the tools' own outputs")

unlink(c(test_home, test_app_home), recursive = TRUE)
cat("All hub bridge tests passed.\n")
