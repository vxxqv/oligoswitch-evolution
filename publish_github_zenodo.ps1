# Windows PowerShell 5 can expose successful native-program stderr output as a
# NativeCommandError. Native exit codes are checked explicitly below.
$ErrorActionPreference = "Continue"

$RepositoryName = "oligoswitch-evolution"
$ReleaseTag = "v0.1.0"
$GitHubAccount = "vxxqv"
$ExpectedRemote = "https://github.com/$GitHubAccount/$RepositoryName.git"
$GitDirectory = Join-Path $PSScriptRoot ".git"
$GitRepositoryArguments = @(
    "-c", "safe.directory=$PSScriptRoot",
    "--git-dir=$GitDirectory",
    "--work-tree=$PSScriptRoot"
)

if (-not (Get-Command git -ErrorAction SilentlyContinue)) {
    throw "Git is required. Install Git for Windows, then run this script again."
}
if (-not (Get-Command gh -ErrorAction SilentlyContinue)) {
    throw "GitHub CLI is required. Install it with: winget install --id GitHub.cli"
}

Set-Location -LiteralPath $PSScriptRoot
# Prevent inherited Git environment variables from redirecting operations away
# from this repository. Every Git command also receives an explicit -C path.
Remove-Item Env:GIT_DIR -ErrorAction SilentlyContinue
Remove-Item Env:GIT_WORK_TREE -ErrorAction SilentlyContinue
gh auth switch --hostname github.com --user $GitHubAccount *> $null
if ($LASTEXITCODE -ne 0) {
    throw "Could not switch GitHub CLI to $GitHubAccount. Run: gh auth login --hostname github.com --git-protocol https --web"
}
gh auth status --hostname github.com
if ($LASTEXITCODE -ne 0) {
    throw "GitHub CLI authentication check failed."
}
$AuthenticatedAccount = gh api user --jq .login
if ($LASTEXITCODE -ne 0) {
    throw "Could not resolve the active GitHub account."
}
$AuthenticatedAccount = $AuthenticatedAccount.Trim()
if ($AuthenticatedAccount -ne $GitHubAccount) {
    throw "GitHub CLI is authenticated as $AuthenticatedAccount, not $GitHubAccount. Run: gh auth login --hostname github.com --git-protocol https --web"
}

if (-not (Test-Path -LiteralPath $GitDirectory)) {
    git init $PSScriptRoot
    if ($LASTEXITCODE -ne 0) { throw "git init failed." }
}
git @GitRepositoryArguments config user.name "Vivaan Patni"
if ($LASTEXITCODE -ne 0) { throw "Could not configure the Git author name." }
git @GitRepositoryArguments config user.email "contact.vpatni@gmail.com"
if ($LASTEXITCODE -ne 0) { throw "Could not configure the Git author email." }
git @GitRepositoryArguments add --all
if ($LASTEXITCODE -ne 0) { throw "git add failed." }
git @GitRepositoryArguments diff --cached --quiet
if ($LASTEXITCODE -ne 0) {
    git @GitRepositoryArguments commit -m "Release OligoSwitch Evolution $ReleaseTag"
    if ($LASTEXITCODE -ne 0) { throw "git commit failed." }
}
git @GitRepositoryArguments branch -M main
if ($LASTEXITCODE -ne 0) { throw "Could not set the main branch." }

gh repo view "$GitHubAccount/$RepositoryName" --json name *> $null
if ($LASTEXITCODE -ne 0) {
    gh repo create "$GitHubAccount/$RepositoryName" --public
    if ($LASTEXITCODE -ne 0) { throw "GitHub repository creation failed." }
}

git @GitRepositoryArguments remote get-url origin *> $null
if ($LASTEXITCODE -ne 0) {
    git @GitRepositoryArguments remote add origin $ExpectedRemote
}
elseif ((git @GitRepositoryArguments remote get-url origin) -ne $ExpectedRemote) {
    git @GitRepositoryArguments remote set-url origin $ExpectedRemote
}
git @GitRepositoryArguments push -u origin main
if ($LASTEXITCODE -ne 0) { throw "Push to $ExpectedRemote failed." }

Start-Process "https://zenodo.org/account/settings/github/" -ErrorAction Stop
Read-Host "Enable $GitHubAccount/$RepositoryName in Zenodo, then press Enter"

gh release view $ReleaseTag --repo "$GitHubAccount/$RepositoryName" *> $null
if ($LASTEXITCODE -eq 0) {
    throw "Release $ReleaseTag already exists. Use a new tag after confirming Zenodo is enabled."
}

gh release create $ReleaseTag --repo "$GitHubAccount/$RepositoryName" --title "OligoSwitch Evolution $ReleaseTag" --notes "Reproducible benchmark, source data, derived results, figure-source data, workflows, and tests."
if ($LASTEXITCODE -ne 0) { throw "GitHub release creation failed." }

Write-Host "GitHub release created. Zenodo will archive the enabled release and mint a DOI."
Write-Host "Return the GitHub repository URL and Zenodo DOI so the publication availability statement and software citation can be finalized."
