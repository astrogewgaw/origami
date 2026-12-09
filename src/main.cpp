#include <CLI11.hpp>

int main(int argc, char* argv[]) {
  CLI::App app{
      "\n"
      " ▄▄▄  ▄▄▄▄  ▄▄  ▄▄▄▄  ▄▄▄  ▄▄   ▄▄ ▄▄ \n"
      "██▀██ ██▄█▄ ██ ██ ▄▄ ██▀██ ██▀▄▀██ ██ \n"
      "▀███▀ ██ ██ ██ ▀███▀ ██▀██ ██   ██ ██ \n"
      "\n"
      "\e[1mCode: \e[4mhttps://github.com/astrogewgaw/origami.\e[m"};
  argv = app.ensure_utf8(argv);
  CLI11_PARSE(app, argc, argv);
  return 0;
}
