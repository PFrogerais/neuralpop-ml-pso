#include "swarm_ui.h"

int main(int argc, char** argv){
  
  Swarm_UI* sui=new Swarm_UI;
  
  sui->show(argc,argv);
  Fl::scheme("plastic");
  
  return Fl::run();
  
  return 0;
}
