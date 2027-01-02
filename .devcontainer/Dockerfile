FROM mcr.microsoft.com/devcontainers/base:noble@sha256:88171bb581e19bbb45db77a16a3a5475e2f9ddce025b044c2e5a69a6a1e24fa1

COPY --from=ghcr.io/prefix-dev/pixi:0.87.0@sha256:956c5b3640095935cec2f98e61decd53d2609dadda284e02b8d298e4ab53d4ab /usr/local/bin/pixi /usr/local/bin/pixi

RUN pixi info \
    && mkdir -p /usr/local/etc/vscode-dev-containers \
    && echo "Welcome to nf-core/modules devcontainer!" > /usr/local/etc/vscode-dev-containers/first-run-notice.txt

USER vscode
WORKDIR /home/vscode

RUN printf '%s\n' \
    'export PROMPT_DIRTRIM=2' \
    "export PS1='\[\e[3;36m\]\w ->\[\e[0m\] '" \
    'eval "$(pixi completion -s bash)"' \
    'if [ -d .pixi/envs/default ]; then eval "$(pixi shell-hook -s bash --as-is --change-ps1 false)"; fi' \
    >> /home/vscode/.bashrc
