import img1 from "../assets/imageHT1.png";
import img2 from "../assets/imageHT2.png";
import img3 from "../assets/imageHT3.png";

const steps = [
  { title: "1. Click Practice Synthesis", img: img1,
    text: "You can find this tab on the left hand side of the screen." },
  { title: "2. Choose Reactions", img: img2,
    text: "On the top of the screen, select the reactions that you want to appear in potential syntheses problems. Click a reaction class to switch it on or off. For example, to add Grignards, select \"Grignard\"; to remove the Sandmeyer reactions, deselect \"Sandmeyer\". To fine-tune, open \"Individual reactions\" and tick or untick single reactions (there is a search box). A class that is only partly selected is shown with stripes." },
  { title: "3. Practice", img: img3,
    text: "Solve the synthesis problem! Your goal is to get from the left molecule to the right molecule using the reagents you know that are typically found in the Orgo I/II curriculum. When you're done, click \"View Solution\" to check your answer. Once you're done checking your answer and are ready to move on, click the \"New Problem\" button." },
];

export default function HowToUse() {
  return (
    <>
      <h2>How To Use This Website</h2>
      {steps.map((s) => (
        <section className="card how-step" key={s.title}>
          <div><h3>{s.title}</h3><p>{s.text}</p></div>
          <img src={s.img} alt="" />
        </section>
      ))}
    </>
  );
}
